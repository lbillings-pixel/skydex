"""Gates 1-4 of docs/prereg.md. Prints only what may be seen before unblinding: counts, central offsets, the null sample, planted stars, Gaia stars and the known movers.
Real movers of types L, T and WD are neither printed nor counted. usage: gates.py <run1 data> <src dir> <gaia.csv> <run1 unblind.json> <colours.json> <cache dir> [stage ...]"""
import csv
import json
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mover as V
import types_ as T

warnings.filterwarnings("ignore"); np.set_printoptions(linewidth=200, suppress=True, precision=3)
T_HST, T_JWST = 2017.9, 2026.95
MB = np.arange(16.0, 22.51, 0.5); DB = np.array([0.045, 0.06, 0.10, 0.20, 0.30, 0.50, 0.70, 1.0, 1.5])


def load(data, src, cache):
    f = Path(cache) / "field.pkl"
    if not f.exists():
        H = V.Hubble(f"{data}/phatter"); Ws = [V.Webb(H, data, src, t) for t in V.mos.TILES]; f.parent.mkdir(parents=True, exist_ok=True); pickle.dump((H, Ws), open(f, "wb"), protocol=5)
    return pickle.load(open(f, "rb"))


def labels(H):
    """Colour type of every red-sample star from Hubble colours alone, with the F814W limit for stars without a good F814W. Counts only."""
    D = H.D; k = np.nonzero(H.R)[0]; col = {c: H.col[c][k] for c in ("F814W-F110W", "F110W-F160W")}; err = {c: H.err[c][k] for c in col}
    for c in ("F090W-F150W", "F150W-F212N"): col[c] = np.full(len(k), np.nan); err[c] = np.full(len(k), np.nan)
    lim = np.where((D["f814w_snr"][k] < 5) & (D["f110w_snr"][k] >= 5), 26.2 - D["f110w_vega"][k], np.nan)  # 26.2: checked in stage frames
    out = np.full(H.n, "", "U5"); out[k] = T.label(col, err, np.nan_to_num(lim, nan=-9)); return out


def nullbox(H, s):
    k = np.nonzero(s)[0]; ok, _ = T.inside({c: H.col[c][k] for c in ("F814W-F110W", "F110W-F160W")}, {c: np.zeros(len(k)) for c in ("F814W-F110W", "F110W-F160W")}, T.NULL); ok &= np.isfinite(H.col["F814W-F110W"][k]) & np.isfinite(H.col["F110W-F160W"][k]); out = np.zeros(H.n, bool); out[k[ok]] = True; return out


def sigmas(H, W):
    return {"R": V.Sigma(W, "f150w", H, H.R, H.D["f160w_crowd"]), "B": V.Sigma(W, "f090w", H, H.B, H.D["f814w_crowd"])}


def frames(H, Ws, a):
    D = H.D; print("PHATTER rows", H.n, "sample R", H.R.sum(), "B", H.B.sum(), "frame", H.frame.sum()); s = (D["f814w_snr"] > 4) & (D["f814w_snr"] < 6); print("F814W at S/N 4-6: median %.2f, 10%% %.2f" % (np.median(D["f814w_vega"][s]), np.percentile(D["f814w_vega"][s], 10)))
    C = [e for e in json.load(open(a["colours"]))["dwarfs"] if None not in (e["F110W"], e["F150W"], e["F160W"])]
    for W in Ws:
        print(W.tile, "R and B stars with both bands", (H.R & W.ok).sum(), (H.B & W.ok).sum(), W.info)
        for b in W.S:
            print("  ", b, "local shift: median", np.nanmedian(W.S[b]["shift"], 0) * 1000, "mas, 5-95%", np.nanpercentile(W.S[b]["shift"], (5, 95), axis=0).ravel() * 1000, "stars used: median", np.median(W.S[b]["nloc"]), "places without", np.isnan(W.S[b]["shift"][:, 0]).mean().round(4))
        S = sigmas(H, W)
        for n, x in S.items(): print("   sigma per axis in mas, sample", n, "by predicted AB magnitude, three crowding classes; share matched within 45 mas and 0.4 mag", round(x.share, 3), "median", x.med * 1000); print("     ", [(float(m), (x.T[i] * 1000).round(1).tolist()) for i, m in enumerate(x.edges[:-1]) if x.N[i].sum() > 60])
        f, t = W.rel["f150w"][0]; z = np.arange(0.3, 1.5, 0.1); syn = [np.median([e["F150W"] - e["F160W"] for e in C if abs(e["F110W"] - e["F160W"] - c) < 0.08] or [np.nan]) for c in z]; print("   F150W-F160W by F110W-F160W: field", f(z).round(2), "dwarf spectra", np.array(syn).round(2)); print("   by magnitude", t(np.arange(16, 22.6, 1.0)).round(3))


def alltypes(H):
    L = labels(H); print("sample R stars in the Webb area by colour label:", {t: int((L == t).sum()) for t in ("T", "L", "M", "other")}); return L


def recall(H, Ws, a, rng=11):
    """Gate 3."""
    r = np.random.default_rng(rng); D = H.D; res = []
    for W in Ws:
        S = sigmas(H, W)
        for smp, b, mask, ref, crowd in (("R", "f150w", H.R, "f160w_vega", "f160w_crowd"), ("B", "f090w", H.B, "f814w_vega", "f814w_crowd")):
            m = D[ref]; k = np.nonzero(mask & W.ok & np.isfinite(W.pred[b]))[0]; faint = D["f814w_snr"][k] < 15; pick = [k[faint][r.permutation(faint.sum())[:12000]]]
            for lo in np.arange(16, 25, 0.5):
                q = k[(m[k] >= lo) & (m[k] < lo + 0.5)]; pick.append(q[r.permutation(len(q))[:4000]])
            k = np.unique(np.concatenate(pick)); d = np.exp(r.uniform(np.log(0.05), np.log(1.0), len(k))); th = r.uniform(0, 2 * np.pi, len(k)); xy = H.xy[k] - np.c_[d * np.cos(th), d * np.sin(th)]
            q, j = cKDTree(H.xy).query(xy, k=8, distance_upper_bound=0.08); mm = np.r_[m, np.nan][np.minimum(j, H.n)]; mm = np.where(np.isfinite(q) & (j != k[:, None]), mm, 99); lost = (np.nan_to_num(mm, nan=99) < (m[k] + 1)[:, None]).any(1)
            e = W.pred[b][k]; R = V.pairs(W, b, xy, e, k, S[smp](e, D[crowd][k])); t, w = W.S[b]["tree"].query(H.xy[k], distance_upper_bound=0.045); hit = np.zeros(len(k), int); hit[R["i"]] = np.where(R["w"] == w[R["i"]], 1, -1); hit[lost] = 0; vis = np.isfinite(t) & (np.abs(np.r_[W.S[b]["mag"], np.nan][np.minimum(w, len(W.S[b]["mag"]))] - e) < V.TOL)
            res.append((smp, m[k], d, hit, lost, D["f814w_snr"][k] < 15, vis))
    out = {}
    for smp in "RB":
        m, d, h, lost, fa, vis = (np.concatenate([x[i] for x in res if x[0] == smp]) for i in range(1, 7)); print("sample", smp, "planted", len(m), "wrong partner", (h < 0).sum(), "fake place too close to a star", lost.mean().round(3)); lo = MB[:-1] if smp == "R" else np.arange(19, 25, 0.5); E = [0.05, 0.06, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0]; print("   mag    n   visible |", E, "| F814W S/N < 15")
        for a0 in lo:
            s = (m >= a0) & (m < a0 + .5); row = [(h[s & (d >= x) & (d < y)] == 1).mean() for x, y in zip(E[:-1], E[1:])]; print("   %.1f %5d  %.2f  " % (a0, s.sum(), vis[s].mean()), np.array(row).round(2), "n=%d %.2f" % ((s & fa).sum(), (h[s & fa & (d > .06) & (d < .3)] == 1).mean() if (s & fa).sum() > 20 else np.nan)); out[smp, float(a0)] = row
        if smp == "R":
            for n, x in (("all", np.ones(len(m), bool)), ("F814W S/N < 15", fa)):
                s = (m >= 18) & (m < 21) & (d >= .06) & (d < .3) & x; print("GATE 3", n, "F160W 18-21, d 0.06-0.30:", s.sum(), "planted, found", (h[s] == 1).mean().round(3) if s.any() else None)
                s = (m >= 21) & (m < 22.5) & (d >= .06) & (d < .3) & x; print("       ", n, "F160W 21-22.5:", s.sum(), "planted, found", (h[s] == 1).mean().round(3) if s.any() else None)
    return out


def nulls(H, Ws, a):
    """Gate 4: (a) null sample times the number of stars per type box, (b) shifted unmatched stars."""
    L = labels(H); D = H.D; rng = np.random.default_rng(4); path = a["colours"]; tot = {}
    for smp, b, mask, ref, crowd in (("R", "f150w", H.R, "f160w_vega", "f160w_crowd"), ("B", "f090w", H.B, "f814w_vega", "f814w_crowd")):
        m = D[ref]; base = mask if smp == "R" else (D["f814w_snr"] >= 10) & (np.abs(D["f814w_sharp"]) < .2) & (D["f814w_crowd"] < .6) & (m >= 19) & (m < 25); N = nullbox(H, base); edges = MB if smp == "R" else np.arange(19, 25.01, 0.5); A = np.zeros((len(edges) - 1, len(DB) - 1)); n0 = np.zeros(len(edges) - 1); nt = {t: np.zeros(len(edges) - 1) for t in (("T", "L", "M") if smp == "R" else ("WD",))}; sh = {t: np.zeros(len(DB) - 1) for t in nt}
        for W in Ws:
            S = sigmas(H, W); k = np.nonzero(N & W.ok & np.isfinite(W.pred[b]))[0]; e = W.pred[b][k]; R = V.pairs(W, b, H.xy[k], e, k, S[smp](e, D[crowd][k])); A += np.histogram2d(m[k[R["i"]]], R["d"], (edges, DB))[0]; n0 += np.histogram(m[k], edges)[0]
            for t in nt:
                kt = np.nonzero(mask & W.ok & np.isfinite(W.pred[b]) & ((L == t) if smp == "R" else True))[0]; nt[t] += np.histogram(m[kt], edges)[0]; e = W.pred[b][kt]; free = ~V.still(W, b, H.xy[kt], e); kf = kt[free]; e = e[free]
                for i in range(8):
                    q, th = rng.uniform(4, 8), rng.uniform(0, 2 * np.pi); xy = H.xy[kf] + [q * np.cos(th), q * np.sin(th)]; P = V.pairs(W, b, xy, e, np.full(len(kf), -2), S[smp](e, D[crowd][kf])); g = np.ones(len(P), bool)
                    if smp == "B":
                        r = kf[P["i"]]; g = T.white_dwarf(m[r], H.col["F475W-F814W"][r], H.col["F814W-F110W"][r], H.err["F814W-F110W"][r], P["d"] / (T_JWST - T_HST), path)[0]
                    sh[t] += np.histogram(P["d"][g], DB)[0] / 8
        print("sample", smp, "null stars by magnitude", n0.astype(int), "\n  false pairs of the null sample by magnitude (rows) and separation", DB); print(np.c_[edges[:-1], A])
        with np.errstate(all="ignore"): rate = np.nan_to_num(A / n0[:, None])
        for t in nt:
            fa = nt[t][:, None] * rate; print("  type", t, "stars", nt[t].astype(int), "\n    expected false (a) blends by separation", fa.sum(0).round(2), "(b) chance", sh[t].round(2)); print("    GATE 4", t, "sum up to each separation", dict(zip(DB[1:].tolist(), np.cumsum(fa.sum(0) + sh[t]).round(2).tolist()))); print("    (a) by magnitude", fa.sum(1).round(2)); tot[t] = (fa, sh[t])
    return tot


def controls(H, Ws, a):
    """Gates 1 and 2: Gaia stars and the known movers of the earlier run, through the real rule."""
    D = H.D; allR = {}
    G = [r for r in csv.DictReader(open(a["gaia"])) if r["pmra"] not in ("", "null") and float(r["pmra_error"]) < 1 and float(r["pmdec_error"]) < 1 and r["unreliable_astrometry"] != "true"]; f = lambda k: np.array([float(r[k]) if r[k] not in ("", "null") else np.nan for r in G]); dt = T_HST - f("ref_epoch"); g = V.plane(f("ra") + f("pmra") / 3.6e6 * dt / np.cos(np.radians(f("dec"))), f("dec") + f("pmdec") / 3.6e6 * dt); pm = np.c_[f("pmra"), f("pmdec")]; bright = cKDTree(H.xy[H.R]); q, j = bright.query(g, distance_upper_bound=0.12); ok = np.isfinite(q); row = np.nonzero(H.R)[0][np.minimum(j, H.R.sum() - 1)]
    print("Gaia stars with motions, without those flagged unreliable_astrometry (A1)", len(G), "in sample R", ok.sum(), "offset Gaia-PHATTER", np.median(g[ok] - H.xy[row[ok]], 0) * 1000, "mas"); OUT = []
    known = [r for r in json.load(open(a["known"])) if r["moved"] and not r["sat150"]]; kr = [int(np.argmin(np.hypot(*(H.xy - V.plane([r["ra"]], [r["dec"]])).T))) for r in known]; found = {}
    for W in Ws:
        S = sigmas(H, W); s = W.S["f150w"]; use = ok & W.ok[row] & np.isfinite(W.pred["f150w"][row]) & (W.pred["f150w"][row] > 17.0); k = np.nonzero(use)[0]; r = row[k]; e = W.pred["f150w"][r]; P = V.pairs(W, "f150w", H.xy[r], e, r, S["R"](e, D["f160w_crowd"][r])); got = np.zeros(len(k), bool); got[P["i"]] = True; w = np.full(len(k), -1); w[P["i"]] = P["w"]; q, j = s["tree"].query(H.xy[r], distance_upper_bound=0.045); near = ~got & np.isfinite(q); w[near] = j[near]; h = w >= 0
        drop = np.full(len(k), -1); m = {x: n for n, x in enumerate(s["fid"])}; drop = np.array([m.get(x, -1) for x in r]); c, n = V.local(s["tr"], s["off"], H.xy[r], drop=drop); d = np.where(h[:, None], s["raw"][w] - H.xy[r] - c, np.nan); OUT.append(np.c_[k, r, e, d, pm[k], got, np.hypot(*pm[k].T)])
        kk = np.array([x for x in kr if H.R[x] and W.ok[x] and np.isfinite(W.pred["f150w"][x])], int)
        if len(kk):
            e = W.pred["f150w"][kk]; P = V.pairs(W, "f150w", H.xy[kk], e, kk, S["R"](e, D["f160w_crowd"][kk]))
            for x in kk: found.setdefault(int(x), None)
            for p in P: found[int(p["row"])] = (round(float(p["d"]), 3), round(float(p["dx"]), 3), round(float(p["dy"]), 3), int(p["alt"]))
    O = np.concatenate(OUT); _, u = np.unique(O[:, 0], return_index=True); O = O[u]; dT = T_JWST - T_HST; mv = O[:, 8] * dT / 1000 >= 0.06; h = np.isfinite(O[:, 3]); print("Gaia stars tested", len(O), "with a Webb partner", h.sum(), "moved by 0.06 arcsec or more by Gaia", mv.sum(), "found by the rule", int(O[mv, 7].sum()))
    if (mv & h).sum() > 5:
        s = mv & (O[:, 7] == 1); x, y = O[s, 5:7].ravel() / 1000, O[s, 3:5].ravel(); slope = (x * y).sum() / (x * x).sum(); print("time base from the movers' slope %.2f yr (assumed %.2f)" % (slope, dT))
    for n, s in (("all", h), ("moved", mv & (O[:, 7] == 1)), ("not moved", h & ~mv)):
        r = O[s, 3:5] * 1000 / dT - O[s, 5:7]; print("GATE 1", n, s.sum(), "pipeline minus Gaia, mas/yr: median", np.median(r, 0).round(2), "scatter", (1.4826 * np.median(np.abs(r - np.median(r, 0)), 0)).round(2))
    print("GATE 1 recall %d of %d" % (O[mv, 7].sum(), mv.sum()), "missed (row, AB, pm, F160W crowd):", [(int(x[1]), round(float(x[2]), 2), round(float(x[8]), 1), round(float(D["f160w_crowd"][int(x[1])]), 2)) for x in O[mv & (O[:, 7] == 0)]])
    print("GATE 2 known movers", len(known), "meeting the cuts", len(found), "found", sum(v is not None for v in found.values()))
    for x, kn in zip(kr, known): print("  ", kn["row"], round(kn["f160w"], 2), "earlier", [round(v, 3) for v in kn["moved"][0][:3]], "here", found.get(x, "not in the sample or no data"))


if __name__ == "__main__":
    a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); st = sys.argv[7:] or ["frames", "types", "controls", "recall", "nulls"]; H, Ws = load(a["data"], a["src"], a["cache"])
    for s in st:
        print("=====", s, flush=True); dict(frames=frames, types=lambda H, W, a: alltypes(H), controls=controls, recall=recall, nulls=nulls)[s](H, Ws, a)

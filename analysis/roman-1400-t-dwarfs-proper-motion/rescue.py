"""Amendment A8: one pass over the sources the search missed. Cuts, limits and zero points are the frozen ones; the 26 are not touched.
usage: rescue.py phot  <pairs.npz> <video dir> <lists.npz> <phot2.npz> <catalogue dir> [...]        photometry again with the right look-up place (prints no colour)
       rescue.py count <the eight arguments of leak.py, the last ignored> <phot2.npz> <epochs.json> <out.json>     counts only: look-up loss by tile, false motions of galaxies with the date-corrected rule
       rescue.py open  <the eight arguments of leak.py, the last being survivors.json> <phot2.npz> <epochs.json> <photometry.json> <out.json>     RUN ONCE"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
H_ = Path(__file__).resolve().parent; sys.path.insert(0, str(H_)); from motion import xy
EDGE = [0, 34.9625, 36.0375, 99]; TILES = ("west", "centre", "east"); OVER = ((34.86, 35.07, (0, 1)), (35.93, 36.14, (1, 2)))
def frame(A, f129):
    """VIDEO detection place -> Roman place: median difference of the 25 nearest still stars (J 19 to 22.5, J shift under 0.15 arcsec)"""
    new = xy(A[:, 16], A[:, 17]) + np.nan_to_num(A[:, 8:10]); d, i = cKDTree(f129[:, :2]).query(new); v = f129[i, :2] - new; ref = (d < .7) & (A[:, 4] > 19) & (A[:, 4] < 22.5) & (np.hypot(*A[:, 8:10].T) < .15); return np.median(v[ref][cKDTree(new[ref]).query(new, k=25)[1]], 1)
if sys.argv[1] == "phot":
    pz, vd, lz, out, *dirs = sys.argv[2:]; src = (H_ / "phot.py").read_text(encoding="utf8"); a = "+ np.nan_to_num(J) "; assert src.count(a) == 1; F129 = np.load(lz)["f129"]
    g = {"__file__": str(H_ / "phot.py"), "__name__": "x", "frame": lambda A: frame(A, F129)}; exec(src.replace(a, a + "+ frame(A) "), g); g["main"]("point", pz, vd, out, *dirs); sys.exit()
mode = sys.argv[1]; svf = sys.argv[9]; rest = sys.argv[10:]; sys.argv = ["x", *sys.argv[2:10]]; __file__ = str(H_ / "leak.py"); exec((H_ / "leak.py").read_text(encoding="utf8").split("# --- a. ordinary stars of the field")[0])
P2 = dict(np.load(rest[0])); assert (P2["vid"] == P["vid"]).all(); RT = json.load(open(rest[1]))["ratios"]; searched = np.isfinite(P["f129f"]); found = np.isfinite(P2["f129f"])
def rules(A, scaled):
    """frozen motion test; rule e at the right Roman place; scaled: Y and H shifts divided by the tile's ratio before they are compared with J (either tile's in an overlap)"""
    o = {"J": A[:, 8:10], "H": A[:, 10:12], "Y": A[:, 12:14]}; m = {"J": A[:, 4], "H": A[:, 5], "Y": A[:, 6]}; r = {b: np.hypot(*o[b].T) for b in o}; s = {b: sg(b, m[b]) for b in o}; t = np.digitize(A[:, 16], EDGE) - 1; base = np.isfinite(r["J"]) & np.isfinite(m["J"]) & (A[:, 15] == 0) & (m["J"] < 24.2) & (r["J"] >= 5 * s["J"]) & (r["J"] >= .30) & (A[:, 14] <= .06); alt = [t]
    if scaled:
        u = t.copy()
        for a, b, (p, q) in OVER: k = (A[:, 16] > a) & (A[:, 16] < b); u[k] = np.where(t[k] == p, q, p)
        alt.append(u)
    good = np.zeros(len(A), bool)
    for T in alt:
        g = base.copy(); any_ = np.zeros(len(A), bool)
        for b in ("H", "Y"):
            f = np.array([RT[f"{b} {n}"]["ratio"] for n in TILES])[T][:, None] if scaled else 1.; h = np.isfinite(r[b]) & np.isfinite(m[b]); any_ |= h; g &= ~h | ((r[b] >= 3 * s[b]) & (np.hypot(*(np.nan_to_num(o[b]) / f - np.nan_to_num(o["J"])).T) <= 3 * np.hypot(s[b], s["J"])))
        good |= g & any_
    return good
def rule_e(A, k, sh):
    old = xy(A[:, 16], A[:, 17]); out = k.copy()
    for n in np.where(k)[0]:
        o, w = old[n], old[n] + A[n, 8:10]; z = sh[n]
        if np.hypot(*(w - o)) > .45: out[n] = not any(np.hypot(*(L["f146"][x, :2] - w - z)) > .15 for x in T146.query_ball_point(o + z, .35)) and all(np.hypot(*(L["video"][x] - o)) < .3 for x in TV.query_ball_point(w, .5))
    return out
sh = frame(A, L["f129"]); plain, scal = rules(A, 0), rules(A, 1); pe, se_ = rule_e(A, plain, sh), rule_e(A, scal, sh); t = np.digitize(A[:, 16], EDGE) - 1; J = A[:, 4]; mv0 = moved(A)
scope = (~searched & (pe | se_)) | (searched & se_ & ~plain)      # never searched, or searched and lost only to the rule that H, Y and J shifts are equal
if mode == "count":
    G_ = G["pairs"]; shg = frame(G_, L["f129"]) if 0 else np.array([sh[i] for i in cKDTree(xy(A[:, 16], A[:, 17])).query(xy(G_[:, 16], G_[:, 17]))[1]]); g0, g1 = (rule_e(G_, rules(G_, q), shg) for q in (0, 1)); ev = (np.floor(G_[:, 16] * 10) + np.floor(G_[:, 17] * 10)).astype(int) % 2 == 1
    # share of movers not searched, by tile and J (ESO) under or over 22; numerator and denominator are sources that pass the uncorrected rules with rule e at the right place
    loss = [[round(float((~searched)[pe & (t == i) & c_].mean()), 4) for c_ in (J < 22, J >= 22)] for i in range(3)]; num = [[[int((~searched)[pe & (t == i) & c_].sum()), int((pe & (t == i) & c_).sum())] for c_ in (J < 22, J >= 22)] for i in range(3)]
    o = dict(point_sources=len(A), not_searched=int((~searched).sum()), not_searched_now_found=int((~searched & found).sum()), movers=int(pe.sum()), movers_not_searched=int((pe & ~searched).sum()), loss_by_tile_J_under_over_22=loss, loss_counts=num, scope=dict(total=int(scope.sum()), never_searched=int((scope & ~searched).sum()), equal_shift_rule=int((scope & searched).sum()), with_photometry=int((scope & (found | searched)).sum())),
        searched_movers_failing_only_rule_e_at_the_wrong_place=int((searched & pe & ~mv0).sum()), searched_movers_passing_rule_e_only_at_the_wrong_place=int((searched & mv0 & ~pe).sum()), compact_galaxies=dict(evaluation_cells=int((ev & (G_[:, 15] == 0)).sum()), pass_uncorrected=int((g0 & ev).sum()), pass_date_corrected=int((g1 & ev).sum())), shift_arcsec_5_50_95=np.percentile(np.hypot(*sh.T), [5, 50, 95]).round(3).tolist())
    json.dump(o, open(rest[2], "w"), indent=1); print(json.dumps(o, indent=0)); sys.exit()
PH = json.load(open(rest[2])); ZF = PH["zero_point_shift"]; lim87 = PH["f087_3sigma_limit"]; m, s, p2 = {}, {}, {}      # zero points and F087 limit from photometry.json
for b in BD:
    f = np.where(searched, P[b + "f"], P2[b + "f"]); e = np.where(searched, P[b + "e"], P2[b + "e"]); m[b] = mag(f) - ZF[b]; s[b] = SIG * e / f
for b in ("f087", "f213"): m[b][~(s[b] < SIG / 3)] = np.nan
pick = lambda k: np.where(searched, P[k], P2[k]); cov = np.isfinite(pick("f087lim")) & np.isfinite(pick("f106lim")) & np.isfinite(pick("f146lim")) & np.isfinite(pick("f129f")); sj = 1.6 * (.02 + .1 * 10 ** (.4 * (m["f129"] - 23.6)))
c = cuts(m, s, mJv - mHv, sj) & cov & (J < R["video_j_eso_max"]); SV = {r["video_row"] for r in json.load(open(svf))["rows"]}; base = {int(v) for v in P["vid"][c & mv0 & searched]}; assert base == SV, "the 26 are not reproduced"; rows = []
for i in np.where(c & scope)[0]:
    assert int(P["vid"][i]) not in SV; o = {b: A[i, a:a + 2] for b, a in (("J", 8), ("H", 10), ("Y", 12))}
    rows.append(dict(video_row=int(P["vid"][i]), why="never searched" if not searched[i] else "equal-shift rule", passes_uncorrected_rule=bool(plain[i]), tile=TILES[t[i]], ra_video=float(A[i, 16]), dec_video=float(A[i, 17]), J_eso=float(J[i]), H_eso=float(A[i, 5]), Y_eso=float(A[i, 6]), Ks_eso=float(A[i, 7]), offset_arcsec={b: [float(x) for x in v] for b, v in o.items()}, mag={b: float(m[b][i]) for b in BD}, mag_err={b: float(s[b][i]) for b in BD}, n_exp={b: int(pick(b + "n")[i]) for b in BD}, point_fraction={b: float(pick(b + "pt")[i]) for b in BD}))
rows.sort(key=lambda r: r["J_eso"]); json.dump(dict(scope=int(scope.sum()), found=len(rows), rows=rows), open(rest[3], "w"), indent=1); print("scope", int(scope.sum()), "found", len(rows))
for r in rows: print(r["video_row"], r["why"], r["tile"], f'{r["ra_video"]:.5f} {r["dec_video"]:+.5f} J {r["J_eso"] - 1.192:.2f}', {b: np.round(v, 2).tolist() for b, v in r["offset_arcsec"].items()}, {b: round(v, 2) for b, v in r["mag"].items()}, r["n_exp"], r["point_fraction"])

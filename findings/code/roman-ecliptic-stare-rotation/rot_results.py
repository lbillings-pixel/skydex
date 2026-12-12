"""Rotation pipeline, stage R6: section 7 of docs/04_prereg_rotation.md from the R4 and R5 outputs. Fits nothing new
except the per-segment levels of U >= 2 objects at their own period (for colours).

Rules (fixed in section 11 before this was run):
- Magnitudes: per filter (block), the median of F2 x conv (nJy) over the object's usable epochs of that block, all
  detectors together; AB = 31.4 - 2.5 log10. V = mean over the available filters of AB + (0.15, 0.27, 0.12) for
  (F146, F106, F158). H from the H-G relation, G = 0.15. r, Delta, phase: Horizons from Roman for known objects
  (rot_horizons.py), the circular-orbit rate relation of Phase B (asteroid_lightcurve_snr.csv, after the Delta fix)
  otherwise. D = 1329 km / sqrt(p_V) 10^(-H/5) for p_V = 0.25 and 0.06.
- Colours (U >= 2 only): the null-plus-Fourier model at the object's P_best is fitted to F2 x conv; each segment's level
  is F_s x c_s; per filter, the n-weighted mean magnitude of its segments; F106 - F146 and F158 - F146.
- Fast rotator: rot_period.fast_claim (U >= 2, P_rot < 2.2 h, fitted amplitude >= 0.1 mag, and 2 P_best < 2.2 h when
  the peak count is ambiguous). Super-fast-rotator candidate: fast, all six vetoes passed, D_p25 >= 0.3 km; labelled
  "single-segment" unless n_seg_sig >= 2.
- f_fast per size bin (D_p25 < 0.3 km, >= 0.3 km) = sum over fast objects of 1/eps_i, over N_sel = the selected objects
  in the bin. The development set (K0118, K0047, K0161) is excluded; every number is given with and without the six
  disclosed objects. eps_i from eps_cells_<scheme>.csv (rot_eps.py): object's S/N tercile (section 2 S/N, the same
  edges), P_rot bin, amplitude bin (amplitudes > 1 mag use the top bin).
  Sensitivity "eps_fc": eps_i multiplied by, per tercile, (fast_claim and exact period) / recovered among the R5
  injections with true P < 2.2 h, amplitude >= 0.1 that pass section 2.
- Intervals: Clopper-Pearson 68% and 95% on n_fast / N_sel (unweighted); bootstrap over the N_sel objects (10,000) for
  the weighted f. With n_fast = 0: f < CP95_upper(0, N_sel) / eps_bar, eps_bar the mean over the bin's objects of the
  pooled fast cell of their tercile (P < 2.2 h, amplitude >= 0.1 mag).
- Leak correction (R2 commitment): f_corr = max(0, f - r_leak (N_sel - n_fast) w_bar / N_sel), r_leak = slow (P >= 2.2 h)
  injections labelled fast / slow injections, over injections that pass section 2, all shapes, same scheme; w_bar the
  mean 1/eps_i of the bin's fast objects (or 1/eps_bar if there are none).
- Schemes: B (headline, empirical FAP), frozen, A (frozen rows, U >= 1 only with global FAP <= 7.9e-7).

Usage: python -I rot_results.py <r3 dir> <outputs dir> <k2 published_catalog.csv>
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("rot_period", HERE / "rot_period.py")
rp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rp)

FILT = {0: "F146", 1: "F106", 2: "F158"}
V_OFF = {"F146": 0.15, "F106": 0.27, "F158": 0.12}
DEV = {"K0118", "K0047", "K0161"}
DISCLOSED = {"K0002", "K0031", "K0036", "K0097", "K0113", "K0120"}
T_A = 7.9e-7
PB = [0.4, 1, 2.2, 4.4, 10]
AB = [0.05, 0.1, 0.2, 0.5, 1.0]
RNG = np.random.default_rng(20261212)


def cp(k, n, cl):
    a = (1 - cl) / 2
    lo = float(beta.ppf(a, k, n - k + 1)) if k > 0 else 0.0
    hi = float(beta.ppf(1 - a, k + 1, n - k)) if k < n else 1.0
    return lo, hi


def upper_edge(edges, x):
    """Upper edge of the (lo, hi] bin holding x; values beyond the ends go to the end bins."""
    x = min(max(x, edges[0]), edges[-1])
    for i in range(len(edges) - 1):
        if x <= edges[i + 1]:
            return round(float(edges[i + 1]), 2)
    return round(float(edges[-1]), 2)


def _upper(label):
    """Upper edge of a pandas interval label such as "(0.399, 1.0]"."""
    return round(float(str(label).strip("(]").split(",")[1]), 2)


def hg_phase(alpha_deg, G=0.15):
    a = np.radians(alpha_deg)
    p1 = np.exp(-3.33 * np.tan(a / 2) ** 0.63)
    p2 = np.exp(-1.87 * np.tan(a / 2) ** 1.22)
    return (1 - G) * p1 + G * p2


def colours(A, P_best):
    P = A[(A.kind == "object")].copy()
    P["F2"] = P.F2 * P.conv
    rp.SCALE["cur"] = 1.0
    P = rp.prep(P)
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1 / P.e.to_numpy()
    X0 = rp.basis_null(P)
    _, b = rp.chi2_fit(np.hstack([X0, rp.fourier(t, 1 / P_best)]), y, w)
    segs = sorted(P.seg.unique())
    lev = {}
    for j, s in enumerate(segs):
        g = P[P.seg == s]
        F = float(g.Fs.iloc[0]) * b[2 * j]
        blk = int(g.block.iloc[0])
        lev.setdefault(FILT[blk], []).append((31.4 - 2.5 * np.log10(F) if F > 0 else np.nan, len(g)))
    m = {f: np.average([x for x, _ in v], weights=[n for _, n in v]) for f, v in lev.items()}
    return (m.get("F106", np.nan) - m.get("F146", np.nan), m.get("F158", np.nan) - m.get("F146", np.nan))


def main():
    r3, out, pub = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    root = HERE.parent
    S = pd.read_csv(r3 / "selection.csv").set_index("oid")
    selS = S[S.selected]
    t1, t2 = np.quantile(selS.best_snr_med.to_numpy(float), [1 / 3, 2 / 3])
    C = pd.read_csv(pub).set_index("oid")
    HZ = pd.read_csv(root / "outputs/rotation_results/known_horizons.csv").set_index("oid")
    PBs = pd.read_csv(root / "outputs/phaseB/asteroid_lightcurve_snr.csv").set_index("oid")
    SB = pd.read_csv(root / "outputs/rotation_prereg/rot_known_sbdb_phys.csv").set_index("oid")
    runs = {"B": {o["oid"]: o for o in json.load(open(r3 / "period_emp/periods.json"))["objects"]},
            "frozen": {o["oid"]: o for o in json.load(open(r3 / "period/periods.json"))["objects"]}}
    runs["A"] = {}
    for k, o in runs["frozen"].items():
        o = dict(o)
        if o.get("label") in ("U=1", "U=2", "U=3") and not (o["FAP"] <= T_A):
            o["label"] = "demoted by A"
        runs["A"][k] = o
    cells = {s: pd.read_csv(r3 / f"r5/eps/eps_cells_{s}.csv") for s in runs}
    # sensitivity factor per tercile and scheme (fast_claim & exact) / recovered
    fc_fac = {}
    for s in runs:
        I = pd.read_csv(r3 / f"r5/eps/injections_{s}.csv")
        m = (I.P_h < 2.2) & (I.amp_mag >= 0.1) & (I.snr_bin != "fails s2")
        fc_fac[s] = {b: float((g.fast_claim & (g.match == "exact")).sum()) / max(1, g.recovered.sum())
                     for b, g in I[m].groupby("snr_bin")}
    # leak rate per scheme
    leak = {}
    for s in runs:
        I = pd.read_csv(r3 / f"r5/eps/injections_{s}.csv")
        g = I[(I.P_h >= 2.2) & (I.snr_bin != "fails s2")]
        leak[s] = (int(g.fast_claim.sum()), len(g))
    rows = []
    for oid in S.index:
        A = pd.read_parquet(r3 / f"phot/phot_{oid}.parquet")
        Ao = A[(A.kind == "object") & A.usable.fillna(False).astype(bool)]
        row = {"oid": oid, "status": C.loc[oid, "status"], "known_name": C.loc[oid, "known_name"],
               "selected": bool(S.loc[oid, "selected"]), "dev": oid in DEV, "disclosed": oid in DISCLOSED,
               "snr_s2": S.loc[oid, "best_snr_med"]}
        V = []
        for b, g in Ao.groupby("block"):
            ab = 31.4 - 2.5 * np.log10(np.median(g.F2 * g.conv))
            row[f"AB_{FILT[b]}"] = ab
            V.append(ab + V_OFF[FILT[b]])
        row["V"] = float(np.mean(V)) if V else np.nan
        if oid in HZ.index:
            r, d, al, src = HZ.loc[oid, "r_au"], HZ.loc[oid, "Delta_au"], HZ.loc[oid, "phase_deg"], "Horizons"
        else:
            r, d, al, src = PBs.loc[oid, "r_est_au"], PBs.loc[oid, "Delta_est_au"], PBs.loc[oid, "phase_deg"], "rate relation"
        row.update({"r_au": r, "Delta_au": d, "phase_deg": al, "dist_source": src})
        row["H"] = row["V"] - 5 * np.log10(r * d) + 2.5 * np.log10(hg_phase(al))
        row["H_sbdb"] = SB.loc[oid, "H"] if oid in SB.index else np.nan
        for p in (0.25, 0.06):
            row[f"D_km_p{int(p * 100):02d}"] = 1329 / np.sqrt(p) * 10 ** (-row["H"] / 5)
        row["snr_tercile"] = ("faint" if row["snr_s2"] <= t1 else "mid" if row["snr_s2"] <= t2 else "bright") \
            if row["selected"] else ""
        for s, R in runs.items():
            o = R.get(oid)
            if o is None or "label" not in o:
                row[f"label_{s}"] = "not analysed" if o is None else o.get("status", "")
                continue
            row[f"label_{s}"] = o["label"]
            o2 = dict(o)
            fc = rp.fast_claim(o2)
            row[f"fast_{s}"] = fc
            if s == "B":
                for c in ("P_best_h", "P_rot_h", "sig_P_rot_h", "amp_mag", "FAP", "n_seg_sig", "cycles_total",
                          "cycles_in_best_segment", "single_peaked", "peaks_ambiguous", "peak_margin_sigma", "P_or_halfP",
                          "P_rot_exceeds_Tmax", "Tmax_h", "lower_limit_dm"):
                    row[c] = o.get(c)
                row["n_alias"] = len(o.get("alias_peaks_h", []) or [])
                row["all_vetoes"] = bool(all(o["vetoes_passed"].values()))
            if fc:
                c = cells[s]
                pu, au = upper_edge(PB, o["P_rot_h"]), upper_edge(AB, o["amp_mag"])
                hit = c[(c.snr_bin == row["snr_tercile"]) & (c.Pbin.map(_upper) == pu) & (c.Abin.map(_upper) == au)]
                assert len(hit) == 1, (oid, s, pu, au)
                row[f"eps_{s}"] = float(hit.eps.iloc[0])
                row[f"eps_level_{s}"] = hit.level.iloc[0]
                row[f"eps_fc_{s}"] = row[f"eps_{s}"] * fc_fac[s].get(row["snr_tercile"], 1.0)
            if s == "B":
                # literature definition (P < 2 h, no amplitude cut; Chang+2019, Lo+2020), secondary
                longest = 2 * o["P_best_h"] if o.get("peaks_ambiguous") else o["P_rot_h"]
                fl = bool(o["label"] in ("U=2", "U=3") and o["P_rot_h"] < 2.0 and longest < 2.0)
                row["fastlit_B"] = fl
                if fl:
                    c = cells[s]
                    pu, au = upper_edge(PB, o["P_rot_h"]), upper_edge(AB, o["amp_mag"])
                    hit = c[(c.snr_bin == row["snr_tercile"]) & (c.Pbin.map(_upper) == pu) & (c.Abin.map(_upper) == au)]
                    row["epslit_B"] = float(hit.eps.iloc[0])
        if row.get("label_B", "").startswith("U=") and row.get("label_B") in ("U=2", "U=3"):
            row["col_F106_F146"], row["col_F158_F146"] = colours(A, row["P_best_h"])
        if row.get("fast_B"):
            ok = row["all_vetoes"] and row["D_km_p25"] >= 0.3
            row["sfr_candidate"] = ("" if not ok else "super-fast-rotator candidate" if row["n_seg_sig"] >= 2
                                    else "single-segment super-fast-rotator candidate")
        rows.append(row)
    T = pd.DataFrame(rows)
    T.to_csv(out / "rotation_objects.csv", index=False, float_format="%.5g")
    lines = [f"S/N tercile edges {t1:.2f} {t2:.2f}; selected {int(T.selected.sum())}",
             "leak (slow labelled fast / slow, passing s2): " + str(leak),
             "eps_fc factors: " + json.dumps({s: {k: round(v, 3) for k, v in d.items()} for s, d in fc_fac.items()})]
    # checks of the size scale
    kn = T[T.H_sbdb.notna() & T.selected]
    lines.append(f"H - H_sbdb over {len(kn)} selected known objects: median {np.median(kn.H - kn.H_sbdb):+.3f}, "
                 f"16-84% {np.percentile(kn.H - kn.H_sbdb, 16):+.3f} {np.percentile(kn.H - kn.H_sbdb, 84):+.3f}")
    for o, dk, pv in (("K0063", 2.05, 0.067), ("K0113", 3.8, 0.040), ("K0165", 4.9, 0.046)):
        if o in set(T.oid):
            x = T[T.oid == o].iloc[0]
            dpv = 1329 / np.sqrt(pv) * 10 ** (-x.H / 5)
            lines.append(f"NEOWISE check {o}: D(p_V 0.06) = {x.D_km_p06:.2f} km; at the NEOWISE p_V {pv}: {dpv:.2f} km "
                         f"vs {dk} km (ratio {dpv / dk:.2f}); H {x.H:.2f} (SBDB {x.H_sbdb})")
    # scatter of the rate relation against Horizons for the known objects (sizes of unmatched objects)
    j = HZ.join(PBs[["r_est_au", "Delta_est_au"]]).dropna(subset=["r_est_au"])
    fac = (j.r_au * j.Delta_au) / (j.r_est_au * j.Delta_est_au)
    lines.append(f"rate relation vs Horizons ({len(j)} known): D factor (true/estimated, from r Delta) median "
                 f"{np.median(fac):.3f}, 16-84% {np.percentile(fac, 16):.3f}-{np.percentile(fac, 84):.3f}")
    # f_fast
    fr = []
    defs = [(s, nm, f"fast_{s}", e) for s in runs for nm, e in (("lookup", f"eps_{s}"), ("fast-claim sensitivity", f"eps_fc_{s}"))]
    defs.append(("B", "literature P < 2 h, any amplitude", "fastlit_B", "epslit_B"))
    for c in {d[2] for d in defs} | {d[3] for d in defs}:
        if c not in T:
            T[c] = np.nan
    for s, ename, fcol, epsc in defs:
        for excl in (False, True):
            base = T[T.selected & ~T.dev & (~T.disclosed if excl else True)]
            for nm, binm in (("D_p25 < 0.3 km", base.D_km_p25 < 0.3), ("D_p25 >= 0.3 km", base.D_km_p25 >= 0.3),
                             ("all sizes", pd.Series(True, index=base.index))):
                B = base[binm]
                N = len(B)
                isf = B[fcol].fillna(False).astype(bool)
                fast = B[isf]
                nf = len(fast)
                if True:
                    w = (1 / B[epsc]).where(isf, 0.0).fillna(0.0)
                    f = float(w.sum() / N) if N else np.nan
                    bs = [float(w.to_numpy()[RNG.integers(0, N, N)].sum() / N) for _ in range(10000)] if N else [np.nan]
                    c68, c95 = cp(nf, N, 0.68), cp(nf, N, 0.95)
                    pooled = {tb: cells[s][(cells[s].snr_bin == tb) & cells[s].Pbin.isin(["(0.399, 1.0]", "(1.0, 2.2]"])]
                              for tb in ("faint", "mid", "bright")}
                    ebar_t = {tb: float(g.k.sum() / g.n.sum()) for tb, g in pooled.items()}
                    ebar = float(np.mean([ebar_t[x] for x in B.snr_tercile])) if N else np.nan
                    wbar = float(w[w > 0].mean()) if nf else 1 / ebar
                    k_l, n_l = leak[s]
                    fcorr = max(0.0, f - (k_l / n_l) * (N - nf) * wbar / N) if N else np.nan
                    fr.append({"scheme": s, "eps": ename,
                               "without_disclosed": excl, "bin": nm, "N_sel": N, "n_fast": nf, "f_fast": f,
                               "boot68": (np.percentile(bs, 16), np.percentile(bs, 84)),
                               "boot95": (np.percentile(bs, 2.5), np.percentile(bs, 97.5)),
                               "cp68_unweighted": c68, "cp95_unweighted": c95,
                               "upper95_if_zero": (c95[1] / ebar) if nf == 0 and N else np.nan,
                               "f_fast_leak_corrected": fcorr, "fast_oids": ",".join(fast.oid)})
    F = pd.DataFrame(fr)
    F.to_csv(out / "fast_fraction.csv", index=False, float_format="%.4g")
    lines.append("\nf_fast:")
    for r in F.itertuples():
        lines.append(f"  {r.scheme:6s} {r.eps:34s} excl6={r.without_disclosed!s:5s} {r.bin:16s} N={r.N_sel:3d} n_fast={r.n_fast} "
                     f"f={r.f_fast:.3f} boot68 {r.boot68[0]:.3f}-{r.boot68[1]:.3f} boot95 {r.boot95[0]:.3f}-{r.boot95[1]:.3f} "
                     f"CP95(unw) {r.cp95_unweighted[0]:.3f}-{r.cp95_unweighted[1]:.3f} "
                     f"up95(0) {r.upper95_if_zero:.3f} corr {r.f_fast_leak_corrected:.3f} [{r.fast_oids}]")
    (out / "rotation_results.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

"""Robustness of the blue-mover parallax stack (advisor review 2026-12-10). Both tiles pooled unless stated.
Blue movers = selected targets (eu_std2 rule) with VIS-J < 0.5 and 21 <= VIS < 25.5 (none has a Gaia PM).
Control = non-selected targets, same colour and VIS range (mostly QSOs / compact galaxies; true parallax ~0).
Zero-point (ours - Gaia, G 19-21, RUWE < 1.4) models: (a) linear in VIS-J over -1..1.2; (b) flat blue end = median of
Gaia stars with VIS-J < 0.5; (c) piecewise-linear through the Gaia bin medians (flat below the bluest bin centre).
1. Control stack in colour slices under each model; movers' stack under each model.
2. Null: 20000 random subsets of the control matched to the movers' VIS distribution (nearest-VIS draw), stacked the same
   way -> fraction >= the movers' value.
3. Per tile, and Euclid-only parallax (plxe; its own zero-point models from Gaia).
4. Injections (<injdir>s from eu_inject 0.01-0.4"/yr): stacked parallax (model b) of selected vs non-selected injections at
   20-30 mas/yr -> does selection bias parallax?
5. Photometry: Gaia white dwarfs in our catalogue (parallax/error > 5, M_G > 10, BP-RP < 1.0; redder M_G > 10 stars are M dwarfs): M_VIS vs VIS-J; movers' M_VIS at the
   stacked parallax.
Usage: python -I eu_plxtests.py <caldir1>,<injdir1> <caldir2>,<injdir2> ..."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v))) if len(v) else np.nan
pairs = [a.split(",") for a in sys.argv[1:]]
rows, GA, INJ = [], [], []
for cd, idir in pairs:
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl)
    M = pd.read_csv(os.path.join(cd, "gaia_compare.csv")).merge(F[["rid", "cid", "plx", "splx", "plxe", "splxe", "mvis", "mj"]], on=["rid", "cid"], suffixes=("_g", ""))
    M["vj"] = M.mvis - M.mj; M["tile"] = cd; GA.append(M)
    m = M[(M.ruwe < 1.4) & (M.phot_g_mean_mag >= 18) & (M.phot_g_mean_mag < 21)]
    kp = mad((m.plx - m.parallax - np.median(m.plx - m.parallax)) / np.hypot(m.splx, m.parallax_error))
    kpe = mad((m.plxe - m.parallax - np.median(m.plxe - m.parallax)) / np.hypot(m.splxe, m.parallax_error))
    F["vj"] = F.mvis - F.mj; F["se"] = kp * F.splx; F["see"] = kpe * F.splxe; F["tile"] = cd
    T = targets(F) & np.isfinite(F.vj) & (F.vj < 0.5) & (F.mvis >= 21) & (F.mvis < 25.5)
    rows.append(F[T])
    I = load(idir); I["sel"], I["seff"], _ = rule(I, k, fl)
    inj = pd.read_parquet(os.path.join(idir, "injected.parquet"))[["rid", "v_in"]]
    I = I.merge(inj, on="rid"); I["se"] = kp * I.splx; I["vj"] = I.mvis - I.mj; INJ.append(I)
B = pd.concat(rows); G = pd.concat(GA); IJ = pd.concat(INJ)
g = G[(G.ruwe < 1.4) & (G.phot_g_mean_mag >= 19) & (G.phot_g_mean_mag < 21)]
def models(col):
    d = (g[col] - g.parallax).values; x = g.vj.values; s = (x > -1) & (x < 1.2); xx, dd = x[s], d[s]
    for _ in range(3):
        c = np.polyfit(xx, dd, 1); r = dd - np.polyval(c, xx); kk = np.abs(r) < 3 * mad(r); xx, dd = xx[kk], dd[kk]
    flat = np.median(d[x < 0.5])
    edges = [-1, 0.5, 0.8, 1.0, 1.5, 2.0, 4.0]; cen, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        q = (x >= lo) & (x < hi)
        if q.sum() >= 10: cen.append(np.median(x[q])); med.append(np.median(d[q]))
    print(f"   [{col}] Gaia stars with VIS-J < 0: n {(x < 0).sum()}, median offset {np.median(d[x < 0]) if (x < 0).sum() else np.nan:+.2f}; bluest bin centre VIS-J {cen[0]:+.2f}")
    return {"a_linear": lambda v: np.polyval(c, np.clip(v, -1, 1.2)),
            "b_flat_blue": lambda v: np.full(len(v), flat),
            "c_piecewise": lambda v: np.interp(v, cen, med)}
def wmean(p, s):
    w = 1 / s ** 2; return np.sum(w * p) / np.sum(w), 1 / np.sqrt(np.sum(w))
print("1. zero-point models and stacks (VIS 21-25.5, VIS-J < 0.5):")
Z = models("plx"); res = {}
for name, f in Z.items():
    B["pc"] = B.plx - f(B.vj.values)
    out = []
    for lo, hi in ((-2, 0), (0, 0.25), (0.25, 0.5)):
        c = B[~B.sel & (B.vj >= lo) & (B.vj < hi)]
        if len(c): m, e = wmean(c.pc, c.se); out.append(f"ctl VIS-J {lo:+.2f}..{hi:+.2f}: {m:+.2f}+-{e:.2f} (n {len(c)})")
    mv = B[B.sel]; m, e = wmean(mv.pc, mv.se); res[name] = (m, e)
    print(f"   {name:12s} movers {m:+.2f} +- {e:.2f} mas (n {len(mv)})  |  " + "  ".join(out))
print("2. matched-subset null (model b_flat_blue and c_piecewise):")
rng = np.random.default_rng(5)
for name in ("b_flat_blue", "c_piecewise"):
    B["pc"] = B.plx - Z[name](B.vj.values)
    ctl = B[~B.sel].sort_values("mvis").reset_index(drop=True); mv = B[B.sel]
    idx = np.searchsorted(ctl.mvis.values, mv.mvis.values).clip(0, len(ctl) - 1)
    vals = []
    for _ in range(20000):
        j = (idx + rng.integers(-15, 16, len(idx))).clip(0, len(ctl) - 1)
        s = ctl.iloc[j]; vals.append(wmean(s.pc.values, s.se.values)[0])
    vals = np.array(vals); m0 = res[name][0]
    print(f"   {name:12s} movers {m0:+.2f}; matched control subsets: mean {vals.mean():+.2f}, sd {vals.std():.2f}; fraction >= movers {np.mean(vals >= m0):.4f}")
print("3. per tile and Euclid-only (model b_flat_blue):")
B["pc"] = B.plx - Z["b_flat_blue"](B.vj.values)
for t, s in B[B.sel].groupby("tile"):
    m, e = wmean(s.pc, s.se); print(f"   {t:12s} movers n {len(s)}: {m:+.2f} +- {e:.2f}")
Ze = models("plxe"); B["pce"] = B.plxe - Ze["b_flat_blue"](B.vj.values)
for lab, s in (("movers", B[B.sel]), ("control", B[~B.sel])):
    m, e = wmean(s.pce, s.see); print(f"   Euclid-only parallax, {lab}: {m:+.2f} +- {e:.2f} (n {len(s)})")
print("4. injections at 20-30 mas/yr (all colours; zero-point model a/b by colour not applied - difference only):")
q = IJ[(IJ.v_in >= 0.02) & (IJ.v_in < 0.03) & np.isfinite(IJ.plx)]
for lab, s in (("selected", q[q.sel]), ("not selected", q[~q.sel])):
    m, e = wmean(s.plx, s.se); print(f"   {lab:12s} n {len(s):4d}  raw stacked parallax {m:+.2f} +- {e:.2f}  median VIS-J {s.vj.median():.2f}")
print("5. Gaia white dwarfs in our catalogue (parallax/error > 5, M_G > 10, BP-RP < 1.0; VIS < 19 is saturated in Euclid):")
w = G[(G.parallax / G.parallax_error > 5) & (G.phot_g_mean_mag + 5 * np.log10(G.parallax / 100) > 10) & (G.bp_rp < 1.0)].copy()
w["M_VIS"] = w.mvis + 5 * np.log10(w.parallax / 100); w["M_G"] = w.phot_g_mean_mag + 5 * np.log10(w.parallax / 100)
print(w[["phot_g_mean_mag", "bp_rp", "parallax", "M_G", "mvis", "vj", "M_VIS"]].round(2).to_string())
mv = B[B.sel]
for name, (m, e) in res.items():
    print(f"   movers' M_VIS at stacked parallax ({name}, {m:.2f} mas): VIS 22-23.5 -> {22.75 + 5 * np.log10(m / 100):.1f}; range over movers {mv.mvis.min() + 5 * np.log10(m / 100):.1f}..{mv.mvis.max() + 5 * np.log10(m / 100):.1f}")

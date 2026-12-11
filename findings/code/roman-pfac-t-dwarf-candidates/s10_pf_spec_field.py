"""Per-detector field model of the spectral trace (pf/PLAN.md "SPECTRA"): the cross-dispersion offset a, tilt b, blue
50% edge t_blue and the dispersion scale k as smooth functions of the undispersed detector position (x0, y0), from
isolated bright stars in every given exposure of one detector and element.
Per star (pf/sources.parquet, F129 <= MAGLIM, projected with each exposure's gwcs): isolated = no other source with
F129 <= m + 2.5 whose predicted trace comes within 12 px across the dispersion over overlapping rows. Per row along the
predicted trace: background = median of the pixels 12-40 px either side; centroid = first moment of the 7 px around the
peak within +-8 px of the prediction; rows with a 7-px sum >= 5 x the background noise are used; robust line
x = x0 + a + b (y - y0) (two 3-sigma clips). Profile: 7-px aperture along the fitted line; t = sign (y - y0);
t_blue, t_red = 50% crossings (outside level 8-30 rows beyond, plateau 5-20 rows inside, iterated). Model edges:
the same crossings on the flat-SED effective-area x dispersion curve; k = [P(lam50_red) - P(lam50_blue)] / (t_red - t_blue).
Kept: centroid scatter <= 0.6 px, >= 60% of trace rows used, plateau >= PMIN DN/s at both edges.
Fits a, b, t_blue, k with polynomials of degree 1 and 2 in u = (x0 - 2044)/2044, v = (y0 - 2044)/2044 shared by all
exposures, plus a free offset per exposure (the spectral exposures' gwcs is not aligned to the catalogue, so each pointing
can carry its own offset along and across the dispersion), 3-sigma clipped; reports leave-one-star-out residuals (all
exposures of a star left out together; the star is predicted with the field terms and its exposure's fitted offset), and
the fitted per-exposure offsets.
Amendment S1 (pf/PLAN.md): exposures whose gwcs reference position (detector 2044, 2044) agrees within 0.1" form one
pointing group and share one offset; the degree per quantity is 1 unless degree 2 lowers the LOO rms by >= 10%; the
number of kept stars per group and quantity is reported against the >= 8 rule. (The pilot version is pf_spec_field_pilot.py.)
Usage: python -I pf_spec_field.py <grism|prism> <SCA> <out_prefix> <MAGLIM> <a0> <cx> <cy> <t_blue0> <npz:wcs> [<npz:wcs> ...]
       (cx, cy: initial da/dx, da/dy in px per px; t_blue0: initial blue-edge row offset)  [--pmin=20] [--tbv=0: t_blue0 + tbv (y0 - 2044) / 2044]"""
import sys, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf

PMIN = 20.0
args = [x for x in sys.argv[1:] if not x.startswith("--")]
for x in sys.argv[1:]:
    if x.startswith("--pmin="): PMIN = float(x[7:])
TBV = 0.0  # amendment S10: starting blue-edge row may drift with v = (y0 - 2044) / 2044 (1084 SCA12: ~ -27 rows per unit v)
for x in sys.argv[1:]:
    if x.startswith("--tbv="): TBV = float(x[6:])
el, sca, out = args[0], int(args[1]), args[2]
MAGLIM, a0, cx, cy, tb0 = map(float, args[3:8])
EXPS = [e.split(":") for e in args[8:]]
col = "Grism_1stOrder" if el == "grism" else "Prism"
sign = 1 if el == "grism" else -1
DT = pd.read_csv(f"pf/rti/Spectroscopy_Dispersion_WFI_{el}_dispersion.ecsv", comment="#")
lam_f = np.arange(700.0, 2001.0, 0.05)
Dtab = np.interp(lam_f, DT.iloc[:, 0].values, DT.iloc[:, 1].values)
Pf = np.concatenate([[0], np.cumsum(0.05 / Dtab[:-1])])
P = lambda lam: np.interp(lam, lam_f, Pf)
Pinv = lambda p: np.interp(p, Pf, lam_f, left=np.nan, right=np.nan)
T = pd.read_csv(f"pf/rti/Roman_effarea_v8_SCA{sca:02d}_20240301.ecsv", comment="#", skipinitialspace=True)
wl_tab, A_tab = T.Wave.values * 1000, T[col].values
BE = pd.read_csv(f"pf/rti/Spectroscopy_BandEdges_WFI_{el}_edge_wavelengths.ecsv", comment="#")
e_blue, e_red = BE[BE.SCA == sca].iloc[0, 1], BE[BE.SCA == sca].iloc[0, 2]
mad = lambda v: 1.4826 * np.nanmedian(np.abs(np.asarray(v) - np.nanmedian(v)))


def cross50(t, p, t0, side):
    for _ in range(3):
        o_ = (t - t0) * side
        lo = np.nanmedian(p[(o_ >= 8) & (o_ <= 30)]); hi = np.nanmedian(p[(o_ <= -5) & (o_ >= -20)]); half = 0.5 * (lo + hi)
        w = (np.abs(t - t0) <= 25) & np.isfinite(p); tt, pp = t[w], p[w]
        idx = np.where((pp[:-1] < half) & (pp[1:] >= half))[0] if side < 0 else np.where((pp[:-1] >= half) & (pp[1:] < half))[0]
        if len(idx) == 0: return np.nan, hi
        j = idx[np.argmin(np.abs(tt[idx] - t0))]
        t0 = tt[j] + (half - pp[j]) / (pp[j + 1] - pp[j]) * (tt[j + 1] - tt[j])
    return t0, hi


def model_edge(lam_side, side):
    lam = np.arange(lam_side - 200, lam_side + 200, 0.05)
    m = np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.interp(lam, lam_f, Dtab)
    te, _ = cross50(P(lam), m, P(lam_side), side)
    return float(Pinv(te))


lb, lr = model_edge(e_blue, -1), model_edge(e_red, +1)
LEN0 = (P(lr) - P(lb)) / 0.97  # expected 50%-edge trace length in rows
a_mod = lambda x, y: a0 + cx * (x - 2044) + cy * (y - 2044)
S0 = pd.read_parquet("pf/sources.parquet", columns=["ra", "dec", "m_f129"])
rows = []
REF = {}
for npz, wp in EXPS:
    with asdf.open(wp) as af: w = af.tree["roman"]["wcs_l2"]
    ra0, de0 = w(2044, 2044)
    REF[npz.split("/")[-1][:-4]] = (ra0, de0)
    S = S0[(np.abs(S0.dec - de0) < 0.3) & (np.abs((S0.ra - ra0) * np.cos(np.radians(de0))) < 0.3) & (S0.m_f129 <= MAGLIM + 2.5)].copy()
    S["x0"], S["y0"] = w.invert(S.ra.values, S.dec.values, with_bounding_box=False)
    S = S[(S.x0 > -400) & (S.x0 < 4490) & (S.y0 > -1200) & (S.y0 < 5290)].reset_index(drop=True)
    D = np.load(npz); d = D["data"].astype(np.float32); d[(D["dq"] & 1) != 0] = np.nan
    for i, r in S[S.m_f129 <= MAGLIM].iterrows():
        tbs = tb0 + TBV * (r.y0 - 2044) / 2044  # = tb0 unless --tbv is given
        tmin, tmax = tbs - 30, tbs + LEN0 + 30  # in t
        ys = r.y0 + sign * np.arange(tmin, tmax)
        if ys.min() < 0 or ys.max() > 4087: continue
        xa = r.x0 + a_mod(r.x0, r.y0)
        if xa < 60 or xa > 4028: continue
        O = S[(S.index != i) & (S.m_f129 <= r.m_f129 + 2.5)]
        dxo = np.abs((O.x0 + a_mod(O.x0, O.y0)) - xa)
        dyo = np.abs(O.y0 - r.y0)
        if ((dxo < 12) & (dyo < LEN0 + 60)).any(): continue
        tt = np.arange(tmin, tmax).astype(float); yy = np.round(r.y0 + sign * tt).astype(int)
        tt = sign * (yy - r.y0)  # exact t of each integer row (was off by the fractional part of y0)
        b0 = 0.0
        xc = xa + b0 * (yy - r.y0)
        X = (np.round(xc).astype(int) - 40)[:, None] + np.arange(81)[None, :]
        V = d[yy[:, None], X].astype(float); C = X - xc[:, None]
        bg = np.nanmedian(np.where((np.abs(C) >= 12) & (np.abs(C) <= 40), V, np.nan), 1)
        bs = 1.4826 * np.nanmedian(np.abs(np.where((np.abs(C) >= 12) & (np.abs(C) <= 40), V, np.nan) - bg[:, None]), 1)
        Vb = V - bg[:, None]
        Win = np.where(np.abs(C) <= 8, Vb, -np.inf)
        jp = np.argmax(np.nan_to_num(Win, nan=-np.inf), 1)
        cen = np.full(len(tt), np.nan); s7 = np.full(len(tt), np.nan)
        for k_ in range(len(tt)):
            j0 = jp[k_]; v = Vb[k_, max(j0 - 3, 0):j0 + 4]; xx = X[k_, max(j0 - 3, 0):j0 + 4]
            if np.isfinite(v).sum() < 7: continue
            s7[k_] = v.sum(); vp = np.clip(v, 0, None)
            if vp.sum() > 0: cen[k_] = (xx * vp).sum() / vp.sum()
        use = np.isfinite(cen) & (s7 >= 5 * bs * np.sqrt(7))
        if use.sum() < 30: continue
        yv = yy[use].astype(float) - r.y0; xv = cen[use] - r.x0
        keep = np.ones(use.sum(), bool)
        for _ in range(3):
            A_ = np.c_[np.ones(keep.sum()), yv[keep]]
            (aa, bb), *_ = np.linalg.lstsq(A_, xv[keep], rcond=None)
            res = xv - (aa + bb * yv); s_ = mad(res[keep]); keep = np.abs(res) < max(3 * s_, 0.5)
        scat = mad(res[keep])
        # profile along the fitted line
        xc = r.x0 + aa + bb * (yy - r.y0)
        X = (np.round(xc).astype(int) - 40)[:, None] + np.arange(81)[None, :]
        V = d[yy[:, None], X].astype(float); C = X - xc[:, None]
        bg = np.nanmedian(np.where((np.abs(C) >= 12) & (np.abs(C) <= 40), V, np.nan), 1)
        A7 = np.where(np.abs(C) < 3.5, V - bg[:, None], np.nan)
        prof = np.where(np.isfinite(A7).sum(1) == 7, np.nansum(A7, 1), np.nan)
        tbl, pb = cross50(tt, prof, tbs, -1)
        trd, pr = cross50(tt, prof, tbs + LEN0, +1)
        rows.append(dict(exp=npz.split("/")[-1][:-4], ra=r.ra, dec=r.dec, m_f129=r.m_f129, x0=r.x0, y0=r.y0, a=aa, b=bb, scatter=scat,
                         frac_rows=keep.sum() / len(tt), t_blue=tbl, t_red=trd, plateau_blue=pb, plateau_red=pr,
                         k=(P(lr) - P(lb)) / (trd - tbl) if np.isfinite(trd - tbl) else np.nan))
    del d
R = pd.DataFrame(rows)
R["star"] = (R.ra * 3600 / 0.05).round().astype(int).astype(str) + "_" + (R.dec * 3600 / 0.05).round().astype(int).astype(str)
R.to_csv(out + "_field_stars.csv", index=False)
G = R[(R.scatter <= 0.6) & (R.frac_rows >= 0.6) & (R.plateau_blue >= PMIN) & (R.plateau_red >= PMIN) & np.isfinite(R.k)].copy()
print(f"{el} SCA{sca}: model edges {lb:.2f} / {lr:.2f} nm (table {e_blue} / {e_red}); {len(R)} isolated stars measured in "
      f"{len(EXPS)} exposures, {len(G)} kept ({G.star.nunique()} distinct stars)")


GRP = {}
for e, (ra0, de0) in REF.items():
    for g, (rg, dg) in list(GRP.items()):
        if np.hypot((ra0 - rg) * np.cos(np.radians(de0)), de0 - dg) * 3600 < 0.1:
            GRP[e] = GRP[g]; break
    else:
        GRP[e] = (ra0, de0)
gname = {}
for e in sorted(REF):
    key = GRP[e]
    gname.setdefault(key, e)
G["grp"] = [gname[GRP[e]] for e in G.exp]
print("pointing groups:", {g: sorted(e for e in REF if gname[GRP[e]] == g) for g in sorted(set(gname.values()))})
EXP = sorted(G.grp.unique())


def design(x, y, deg, ex):
    u, v = (x - 2044) / 2044, (y - 2044) / 2044
    c = [u, v] + ([u * u, u * v, v * v] if deg >= 2 else [])
    c += [(ex == e).astype(float) for e in EXP]
    return np.c_[tuple(c)]


models = {}
for q in ("a", "b", "t_blue", "k"):
    for deg in (1, 2):
        X = design(G.x0.values, G.y0.values, deg, G.grp.values); yv = G[q].values; keep = np.ones(len(G), bool)
        for _ in range(4):
            p, *_ = np.linalg.lstsq(X[keep], yv[keep], rcond=None); res = yv - X @ p
            keep = np.abs(res) < max(3 * mad(res[keep]), 1e-6)
        loo = np.full(len(G), np.nan)
        for s in G.star.unique():
            m = keep & (G.star.values != s)
            if m.sum() < X.shape[1] + 2: continue
            if (X[m][:, -len(EXP):].sum(0) == 0).any(): continue  # an exposure with no other star: offset undetermined
            pp, *_ = np.linalg.lstsq(X[m], yv[m], rcond=None)
            idx = np.where((G.star.values == s) & keep)[0]
            loo[idx] = yv[idx] - X[idx] @ pp
        L = loo[np.isfinite(loo)]
        models[f"{q}_deg{deg}"] = dict(coef=p.tolist(), terms=(["u", "v"] + (["uu", "uv", "vv"] if deg >= 2 else []) + [f"off_{e}" for e in EXP]),
                                       n=int(keep.sum()), n_per_exp={e: int((keep & (G.grp.values == e)).sum()) for e in EXP}, fit_rms=float(np.sqrt(np.mean(res[keep] ** 2))),
                                       loo_rms=float(np.sqrt(np.mean(L ** 2))), loo_mad=float(mad(L)),
                                       loo_frac_le1=float(np.mean(np.abs(L) <= 1)), loo_frac_le1p5=float(np.mean(np.abs(L) <= 1.5)))
        mm = models[f"{q}_deg{deg}"]
        print(f"  {q:6s} deg {deg}: n {mm['n']} {list(mm['n_per_exp'].values())}; field {np.round(p[:-len(EXP)], 4)}; offsets {np.round(p[-len(EXP):], 3)}; fit rms {mm['fit_rms']:.3f}; LOO rms {mm['loo_rms']:.3f}, "
              f"MAD {mm['loo_mad']:.3f}, |res| <= 1: {mm['loo_frac_le1']:.2f}, <= 1.5: {mm['loo_frac_le1p5']:.2f}")
sel = {}
for q in ("a", "b", "t_blue", "k"):
    r1, r2 = models[f"{q}_deg1"]["loo_rms"], models[f"{q}_deg2"]["loo_rms"]
    sel[q] = 2 if (np.isfinite(r2) and (not np.isfinite(r1) or r2 <= 0.9 * r1)) else 1
    mm = models[f"{q}_deg{sel[q]}"]
    print(f"  SELECTED {q}: deg {sel[q]} (LOO rms {mm['loo_rms']:.3f}); kept per group {mm['n_per_exp']}; groups with < 8: {[g for g, n in mm['n_per_exp'].items() if n < 8]}")
groups = {g: sorted(e for e in REF if gname[GRP[e]] == g) for g in sorted(set(gname.values()))}
json.dump(dict(element=el, sca=sca, selected=sel, groups=groups, lam50_blue=lb, lam50_red=lr, sign=sign, models=models), open(out + "_field_model.json", "w"), indent=1)
print("wrote", out + "_field_stars.csv", out + "_field_model.json")

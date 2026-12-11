"""Pilot wavelength check (pf/PLAN.md "SPECTRA", step 2) on clean bright stars of one detector-exposure.
Per star (geometry from pf_spec_geom.py; direction, L0 and k from pf_spec_wave.py; same 7-px aperture and per-row
background): the profile along t = sign (y - y0) (t increases with wavelength).
 Edges (model-free): the 50% crossings between the level outside the band (rows 8-30 beyond the edge) and the plateau
   inside (rows 5-20 inside), iterated from the SED-fit prediction: t_blue, and t_red for the grism.
 Model edges: the same 50% crossings on the star's model profile (pre-launch effective area x its catalogue SED, no
   blurring) give lam50_blue, lam50_red; compared with the per-SCA band-edge table.
 Dispersion scale from the edges (grism): k_edge = [P(lam50_red) - P(lam50_blue)] / (t_red - t_blue), P the tabulated
   pixel coordinate at k = 1; compared with the SED-fit k; and the red edge predicted from the blue edge with the
   field-centre table (k = 1), minus lam50_red.
 Independent feature: edge-anchored solution lam(t) = P^-1(P(lam50_blue) + k (t - t_blue)) (k = k_edge for the grism,
   the SED-fit k for the prism); flux f = counts / (Aeff dlam/dt), divided by a running median (W rows), median-stacked
   over stars on a common grid; absorption centroids near Pa beta 1281.8 nm and Pa gamma 1093.8 nm (grism).
Usage: python -I pf_spec_edges.py <npz> <geom.csv> <wave.csv> <Grism_1stOrder|Prism> <SCA> <out_prefix> [SCAT=0.6] [W]"""
import sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.ndimage import median_filter

npz, gcsv, wcsv, col, sca, out = sys.argv[1:7]
sca = int(sca)
SCAT = float(sys.argv[7]) if len(sys.argv) > 7 else 0.6
el = "grism" if col.startswith("Grism") else "prism"
W = int(sys.argv[8]) if len(sys.argv) > 8 else (41 if el == "grism" else 9)
DT = pd.read_csv(f"pf/rti/Spectroscopy_Dispersion_WFI_{el}_dispersion.ecsv", comment="#")
lam_f = np.arange(700.0, 2001.0, 0.05)
Dtab = np.interp(lam_f, DT.iloc[:, 0].values, DT.iloc[:, 1].values)
Pf = np.concatenate([[0], np.cumsum(0.05 / Dtab[:-1])])
P = lambda lam: np.interp(lam, lam_f, Pf)
Pinv = lambda p: np.interp(p, Pf, lam_f, left=np.nan, right=np.nan)
T = pd.read_csv(f"pf/rti/Roman_effarea_v8_SCA{sca:02d}_20240301.ecsv", comment="#", skipinitialspace=True)
wl_tab, A_tab = T.Wave.values * 1000, T[col].values
BE = pd.read_csv(f"pf/rti/Spectroscopy_BandEdges_WFI_{el}_edge_wavelengths.ecsv", comment="#")
tb_blue, tb_red = BE[BE.SCA == sca].iloc[0, 1], BE[BE.SCA == sca].iloc[0, 2]
PIV = {"m_f106": 1056.0, "m_f129": 1290.0, "m_f158": 1577.0, "m_f184": 1837.0}
D = np.load(npz)
d = D["data"].astype(float); d[(D["dq"] & 1) != 0] = np.nan
G = pd.read_csv(gcsv); G = G[(G.scatter <= SCAT) & (~G.clipped)].reset_index(drop=True)
Wv = pd.read_csv(wcsv)
sign = 1 if (Wv.dchi2_down_minus_up > 0).sum() > len(Wv) / 2 else -1
sfx = "up" if sign == 1 else "down"


def profile(r, half):
    yy = np.arange(max(0, int(r.y0) - half), min(4088, int(r.y0) + half))
    prof = np.full(len(yy), np.nan)
    for i, y in enumerate(yy):
        xc = r.x0 + r.a + r.b * (y - r.y0); x1 = int(round(xc)) - 40
        if x1 < 0 or x1 + 81 > 4088: continue
        row = d[y, x1:x1 + 81]; cols = np.arange(x1, x1 + 81) - xc
        bgv = row[(abs(cols) > 8) & np.isfinite(row)]
        if len(bgv) < 30: continue
        m = np.median(bgv)
        for _ in range(3):
            s_ = 1.4826 * np.median(abs(bgv - m)); bgv = bgv[abs(bgv - m) < 3 * s_ + 1e-9]; m = np.median(bgv)
        v = row[abs(cols) < 3.5]
        if np.isfinite(v).sum() == 7: prof[i] = v.sum() - m
    t = sign * (yy - r.y0)
    o = np.argsort(t)
    return t[o].astype(float), prof[o]


def cross50(t, p, t0, side):
    """50% crossing near t0. side=-1: blue edge (outside at smaller t); +1: red edge (outside at larger t)."""
    for _ in range(3):
        out_ = (t - t0) * side
        lo = np.nanmedian(p[(out_ >= 8) & (out_ <= 30)]); hi = np.nanmedian(p[(out_ <= -5) & (out_ >= -20)])
        half = 0.5 * (lo + hi)
        w = (np.abs(t - t0) <= 25) & np.isfinite(p)
        tt, pp = t[w], p[w]
        if side < 0:
            idx = np.where((pp[:-1] < half) & (pp[1:] >= half))[0]
        else:
            idx = np.where((pp[:-1] >= half) & (pp[1:] < half))[0]
        if len(idx) == 0: return np.nan, lo, hi
        j = idx[np.argmin(np.abs(tt[idx] - t0))]
        t0 = tt[j] + (half - pp[j]) / (pp[j + 1] - pp[j]) * (tt[j + 1] - tt[j])
    return t0, lo, hi


def model_edge(lnf, lam_side, side):
    """50% crossing (in nm) of Aeff x SED x dlam/dt near a table edge, same definition as cross50 on a fine grid."""
    lam = np.arange(lam_side - 200, lam_side + 200, 0.05)
    tt = P(lam)  # pixel coordinate at k = 1 (the crossing in nm does not depend on k for this local definition)
    m = np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.exp(lnf(lam)) / lam * np.interp(lam, lam_f, Dtab)
    t_e, _, _ = cross50(tt, m, P(lam_side), side)
    return float(Pinv(t_e))


rows, specs = [], []
for r in G.itertuples():
    w = Wv[(np.abs(Wv.x0 - r.x0) < 0.2) & (np.abs(Wv.y0 - r.y0) < 0.2)]
    if len(w) == 0: continue
    w = w.iloc[0]; L0, k = w[f"L0_{sfx}"], w[f"k_{sfx}"]
    mags = {kk: getattr(r, kk) for kk in PIV}
    lp = np.array([PIV[kk] for kk in PIV]); fv = np.array([10 ** (-0.4 * mags[kk]) for kk in PIV]); good = np.isfinite(fv)
    if good.sum() < 3: continue
    lnf = (lambda lp_, fv_: (lambda lam: np.interp(np.log(lam), np.log(lp_), np.log(fv_))))(lp[good], fv[good])
    t, p = profile(r, 1100 if el == "grism" else 300)
    tpred = lambda lam: (P(lam) - P(L0)) / k
    tb, lo_b, hi_b = cross50(t, p, tpred(tb_blue), -1)
    lmb = model_edge(lnf, tb_blue, -1)
    rec = dict(m_f129=r.m_f129, x0=round(r.x0, 1), y0=round(r.y0, 1), L0=L0, k_sed=k, t_blue=round(tb, 2), plateau_blue=round(hi_b, 2),
               lam50_blue_model=round(lmb, 2), lam_blue_sedfit=round(float(Pinv(P(L0) + tb * k)), 2))
    if True:  # red edge for both; the prism's is informational (table: not fully calibrated > 1600 nm)
        tr, lo_r, hi_r = cross50(t, p, tpred(tb_red), +1)
        lmr = model_edge(lnf, tb_red, +1)
        ke = (P(lmr) - P(lmb)) / (tr - tb)
        rec.update(t_red=round(tr, 2), lam50_red_model=round(lmr, 2), lam_red_sedfit=round(float(Pinv(P(L0) + tr * k)), 2),
                   k_edge=round(ke, 4), red_pred_k1_minus_model=round(float(Pinv(P(lmb) + (tr - tb))) - lmr, 2))
    kk_use = ke if el == "grism" else k
    rows.append(rec)
    if not np.isfinite(tb) or not np.isfinite(kk_use): continue
    lam = Pinv(P(lmb) + (t - tb) * kk_use)
    dl = np.interp(lam, lam_f, Dtab) * kk_use
    f = p / (np.interp(lam, wl_tab, A_tab, left=np.nan, right=np.nan) * dl)
    f[(lam < tb_blue + 15) | (lam > (tb_red - 15 if el == "grism" else 1600))] = np.nan
    cont = median_filter(np.nan_to_num(f, nan=np.nanmedian(f)), size=W, mode="nearest")
    specs.append((r.m_f129, lam, f / cont))
R = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(f"{el} SCA{sca}: direction {'+y' if sign > 0 else '-y'}; table edges blue {tb_blue}, red {tb_red} nm; {len(R)} stars")
print(R.to_string(index=False))
mad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))
print(f"\nmodel 50% edge minus table edge: blue {np.nanmedian(R.lam50_blue_model) - tb_blue:+.2f} nm, red {np.nanmedian(R.lam50_red_model) - tb_red:+.2f} nm")
print(f"blue edge on each star's SED-fit solution minus model edge: median {np.nanmedian(R.lam_blue_sedfit - R.lam50_blue_model):+.2f} nm "
      f"(MAD {mad(R.lam_blue_sedfit - R.lam50_blue_model):.2f})")
if True:
    print(f"red edge on the SED-fit solution minus model edge: median {np.nanmedian(R.lam_red_sedfit - R.lam50_red_model):+.2f} nm (MAD {mad(R.lam_red_sedfit - R.lam50_red_model):.2f})")
    print(f"k_edge median {np.nanmedian(R.k_edge):.4f} (MAD {mad(R.k_edge):.4f}) vs SED-fit k median {np.nanmedian(R.k_sed):.3f}; "
          f"red edge predicted from the blue edge with the field-centre table (k = 1) minus model red edge: median "
          f"{np.nanmedian(R.red_pred_k1_minus_model):+.1f} nm (MAD {mad(R.red_pred_k1_minus_model):.1f})")
grid = np.arange(tb_blue + 15, (tb_red - 15) if el == "grism" else 1600, 0.5 if el == "grism" else 2.0)
st = np.array([np.interp(grid, l[np.isfinite(l)], s[np.isfinite(l)], left=np.nan, right=np.nan) for _, l, s in specs])
stack = np.nanmedian(st, 0)
pd.DataFrame({"lam_nm": grid, "stack": stack, "n": np.isfinite(st).sum(0)}).to_csv(out + "_stack.csv", index=False)
if el == "grism":
    for nm, l0 in (("Pa beta", 1281.8), ("Pa gamma", 1093.8)):
        w = (grid > l0 - 12) & (grid < l0 + 12)
        dep = 1 - stack[w]
        c = np.nansum(grid[w] * np.clip(dep, 0, None)) / np.nansum(np.clip(dep, 0, None))
        jmin = np.nanargmin(stack[w])
        print(f"{nm} {l0} nm: stack minimum at {grid[w][jmin]:.1f} nm (depth {dep[jmin]:.3f}); depth-weighted centroid {c:.1f} nm; "
              f"offset {c - l0:+.1f} nm; continuum scatter (MAD, |lam - line| 15-40 nm) "
              f"{mad(stack[(np.abs(grid - l0) > 15) & (np.abs(grid - l0) < 40)]):.4f}")
fig, ax = plt.subplots(1, 1, figsize=(11, 3.5))
for m, l, s in specs: ax.plot(l, s, lw=0.3, alpha=0.4)
ax.plot(grid, stack, "k-", lw=1)
for l0 in ((1281.8, 1093.8, 1004.9) if el == "grism" else ()): ax.axvline(l0, color="r", lw=0.6, ls=":")
ax.set_ylim(0.8, 1.15); ax.set_xlabel("nm (edge-anchored)"); ax.set_title(f"{el} SCA{sca}: continuum-normalised star spectra (grey) and median stack (black)", fontsize=8)
fig.tight_layout(); fig.savefig(out + "_stack.png", dpi=90)
print("wrote", out + "_stack.csv", out + "_stack.png")

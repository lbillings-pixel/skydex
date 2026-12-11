"""Prism wavelength check with an independent feature (pf/PLAN.md "SPECTRA", pilot step 2): the water bands of red
field stars against the SpeX prism spectral standards (pf/spex, SPLAT STANDARDS_DWARF_SPEX-PRISM, M0-L9).
Per clean star with F106 - F158 >= CMIN (catalogue, AB): 7-px aperture profile along its trace (as pf_spec_wave.py);
blue and red 50% edges t_blue, t_red (as pf_spec_edges.py); edge-anchored wavelength solution
lam(t) = P^-1(P(lam50_blue) + k (t - t_blue)) with the star's own two-edge scale k = [P(lam50_red) - P(lam50_blue)] /
(t_red - t_blue) (KDET, the detector's median, is only the fallback when the red edge is not found); traces whose blue
edge is > 15 px from the stars' median, or k outside 0.93-1.01, are rejected as misidentified. Model counts(t) =
Aeff(lam) f_lam(lam) lam dlam/dt x (c0 + c1 x + c2 x^2), x = (lam - 1300) / 300 (the polynomial absorbs throughput-shape
errors, so only band-scale features constrain the shift), template smoothed by a 1-px Gaussian, fitted only where
1000 <= lam <= 1600 nm; free: template, c0..c2 (linear), and a shift s of the solution (-6..+6 px, step 0.25).
The test: the scatter and median of s over the stars.
Usage: python -I pf_spec_mdwarf.py <npz> <geom.csv> <wave.csv> <SCA> <KDET> <out_prefix> [CMIN=0.15] [SCAT=0.6]"""
import sys, glob, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

npz, gcsv, wcsv, sca, KDET, out = sys.argv[1:7]
sca, KDET = int(sca), float(KDET)
CMIN = float(sys.argv[7]) if len(sys.argv) > 7 else 0.15
SCAT = float(sys.argv[8]) if len(sys.argv) > 8 else 0.6
DT = pd.read_csv("pf/rti/Spectroscopy_Dispersion_WFI_prism_dispersion.ecsv", comment="#")
lam_f = np.arange(700.0, 2001.0, 0.05)
Dtab = np.interp(lam_f, DT.iloc[:, 0].values, DT.iloc[:, 1].values)
Pf = np.concatenate([[0], np.cumsum(0.05 / Dtab[:-1])])
P = lambda lam: np.interp(lam, lam_f, Pf)
Pinv = lambda p: np.interp(p, Pf, lam_f, left=np.nan, right=np.nan)
T = pd.read_csv(f"pf/rti/Roman_effarea_v8_SCA{sca:02d}_20240301.ecsv", comment="#", skipinitialspace=True)
wl_tab, A_tab = T.Wave.values * 1000, T["Prism"].values
BE = pd.read_csv("pf/rti/Spectroscopy_BandEdges_WFI_prism_edge_wavelengths.ecsv", comment="#")
tb_blue = BE[BE.SCA == sca].iloc[0, 1]
STD = pd.read_csv("pf/spex/standards.csv")
STD = STD[STD.SPT.str[0].isin(["M", "L"])]
tmpl = {}
for r in STD.itertuples():
    dd = fits.open(f"pf/spex/{r.FILENAME}.gz")[0].data
    w, f = dd[0] * 1000, dd[1]; ok = np.isfinite(w) & np.isfinite(f)
    tmpl[r.SPT] = (w[ok], f[ok])
D = np.load(npz)
d = D["data"].astype(float); d[(D["dq"] & 1) != 0] = np.nan
G = pd.read_csv(gcsv); G = G[(G.scatter <= SCAT) & (~G.clipped)].reset_index(drop=True)
G = G[(G.m_f106 - G.m_f158) >= CMIN].reset_index(drop=True)
Wv = pd.read_csv(wcsv)
sign = 1 if (Wv.dchi2_down_minus_up > 0).sum() > len(Wv) / 2 else -1


def profile(r, half=300):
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
    t = sign * (yy - r.y0); o = np.argsort(t)
    return t[o].astype(float), prof[o]


def cross50(t, p, t0, side):
    for _ in range(3):
        o_ = (t - t0) * side
        lo = np.nanmedian(p[(o_ >= 8) & (o_ <= 30)]); hi = np.nanmedian(p[(o_ <= -5) & (o_ >= -20)]); half = 0.5 * (lo + hi)
        w = (np.abs(t - t0) <= 25) & np.isfinite(p); tt, pp = t[w], p[w]
        idx = np.where((pp[:-1] < half) & (pp[1:] >= half))[0] if side < 0 else np.where((pp[:-1] >= half) & (pp[1:] < half))[0]
        if len(idx) == 0: return np.nan
        j = idx[np.argmin(np.abs(tt[idx] - t0))]
        t0 = tt[j] + (half - pp[j]) / (pp[j + 1] - pp[j]) * (tt[j + 1] - tt[j])
    return t0


def model_edge_blue():
    lam = np.arange(tb_blue - 200, tb_blue + 200, 0.05); tt = P(lam)
    m = np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.interp(lam, lam_f, Dtab)  # flat SED is enough for the edge
    return float(Pinv(cross50(tt, m, P(tb_blue), -1)))


lam50b = model_edge_blue()
shifts = np.arange(-6, 6.01, 0.25)


def model_edge_red():
    tr_tab = BE[BE.SCA == sca].iloc[0, 2]
    lam = np.arange(tr_tab - 200, tr_tab + 200, 0.05); tt = P(lam)
    m = np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.interp(lam, lam_f, Dtab)
    return float(Pinv(cross50(tt, m, P(tr_tab), +1))), tr_tab


lam50r, tb_red = model_edge_red()
pre = []
for r in G.itertuples():
    L0 = Wv[(np.abs(Wv.x0 - r.x0) < 0.2) & (np.abs(Wv.y0 - r.y0) < 0.2)]
    if len(L0) == 0: continue
    w = L0.iloc[0]; sfx = "up" if sign == 1 else "down"
    t, p = profile(r)
    tb = cross50(t, p, (P(tb_blue) - P(w[f"L0_{sfx}"])) / w[f"k_{sfx}"], -1)
    tr = cross50(t, p, (P(tb_red) - P(w[f"L0_{sfx}"])) / w[f"k_{sfx}"], +1)
    pre.append((r, t, p, tb, tr))
tbm = np.nanmedian([x[3] for x in pre])
rows, figs = [], []
for r, t, p, tb, tr in pre:
    if not np.isfinite(tb) or abs(tb - tbm) > 15: continue
    kst = (P(lam50r) - P(lam50b)) / (tr - tb) if np.isfinite(tr) else KDET
    if not 0.93 <= kst <= 1.01: continue
    ok = np.isfinite(p)
    sig = 1.4826 * np.nanmedian(np.abs(np.diff(p[ok]))) / np.sqrt(2)
    best = (np.inf, None)
    chis = {}
    for spt, (tw, tf) in tmpl.items():
        cs = []
        for s in shifts:
            lam = Pinv(P(lam50b) + (t - tb + s) * kst)
            fit = ok & (lam >= 1000) & (lam <= 1600)
            dl = np.interp(lam, lam_f, Dtab) * kst
            mod = np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.interp(lam, tw, tf, left=np.nan, right=np.nan) * lam * dl
            mod = gaussian_filter1d(np.nan_to_num(mod), 1.0)
            x = (lam[fit] - 1300) / 300; mm, pp = mod[fit], p[fit]
            Am = np.c_[mm, mm * x, mm * x * x]
            cf, *_ = np.linalg.lstsq(Am, pp, rcond=None)
            c = ((pp - Am @ cf) ** 2).sum() / sig ** 2
            cs.append(c)
            if c < best[0]: best = (c, (spt, s, cf, int(fit.sum())))
        chis[spt] = np.array(cs)
    spt, s, K, nfit = best[1]
    c = chis[spt]; j = int(np.argmin(c))
    # 1-sigma interval from delta chi2 = 1 after rescaling chi2 to reduced chi2 = 1 at the minimum
    cr = c / (c[j] / max(nfit - 2, 1))
    inside = shifts[cr <= cr[j] + 1]
    s_lo, s_hi = inside.min(), inside.max()
    s0 = np.array([chis[k][np.argmin(np.abs(shifts))] for k in chis])
    rows.append(dict(m_f129=r.m_f129, x0=round(r.x0, 1), y0=round(r.y0, 1), c106_158=round(r.m_f106 - r.m_f158, 2), k_star=round(kst, 4),
                     best_spt=spt, shift_px=s, shift_lo=s_lo, shift_hi=s_hi,
                     shift_nm_at_1400=round(s * kst * float(np.interp(1400, lam_f, Dtab)), 1),
                     redchi2=round(c[j] / max(nfit - 2, 1), 2), best_spt_at_zero_shift=list(chis)[int(np.argmin(s0))], n_rows=nfit))
    figs.append((r, t, p, tb, spt, s, kst))
R = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(f"prism SCA{sca}: edge-anchored solution, blue model edge {lam50b:.2f} nm, k = {KDET}; stars with F106-F158 >= {CMIN}: {len(R)}")
print(R.to_string(index=False))
R.to_csv(out + "_mdwarf.csv", index=False)
inner = R[(R.shift_px.abs() < 5.9)]
mad_ = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
print(f"shift over {len(inner)} stars not at the grid edge: median {inner.shift_px.median():+.2f} px = {inner.shift_nm_at_1400.median():+.1f} nm at 1400 nm; "
      f"MAD {mad_(inner.shift_px.values):.2f} px; mean {inner.shift_px.mean():+.2f} +- {inner.shift_px.std(ddof=1) / np.sqrt(max(len(inner), 1)):.2f} px")
fig, axs = plt.subplots(max(len(figs), 1), 1, figsize=(9, 2.3 * max(len(figs), 1)))
for ax, (r, t, p, tb, spt, s, kst) in zip(np.atleast_1d(axs), figs):
    tw, tf = tmpl[spt]
    for ss, cc in ((0.0, "b"), (s, "r")):
        lam = Pinv(P(lam50b) + (t - tb + ss) * kst); dl = np.interp(lam, lam_f, Dtab) * kst
        mod = gaussian_filter1d(np.nan_to_num(np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.interp(lam, tw, tf, left=np.nan, right=np.nan) * lam * dl), 1.0)
        fit = np.isfinite(p) & (lam >= 1000) & (lam <= 1600)
        x = (lam - 1300) / 300; Am = np.c_[mod, mod * x, mod * x * x]
        cf, *_ = np.linalg.lstsq(Am[fit], p[fit], rcond=None)
        ax.plot(lam, Am @ cf, cc + "-", lw=0.8, label=f"{spt}, shift {ss:+.2f} px")
    lam = Pinv(P(lam50b) + (t - tb) * kst)
    ax.plot(lam, p, "k-", lw=0.5); ax.axvspan(1000, 1600, color="0.92", zorder=-1)
    ax.set_xlim(700, 1900); ax.legend(fontsize=6); ax.tick_params(labelsize=6)
    ax.set_title(f"F129 {r.m_f129:.2f} at ({r.x0:.0f},{r.y0:.0f}), F106-F158 {r.m_f106 - r.m_f158:+.2f}", fontsize=7)
fig.tight_layout(); fig.savefig(out + "_mdwarf.png", dpi=80)

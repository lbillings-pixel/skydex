"""Pilot noise test (pf/PLAN.md "SPECTRA", step 3): predicted S/N of a candidate's spectrum in one detector-exposure,
WITHOUT extracting the candidate. Wavelength scale from pf_spec_wave.py (direction preferred by most stars; median L0
and dispersion scale k; tabulated dispersion curve). Noise: the same 7-px aperture placed along lines parallel to the
candidate's predicted trace but offset by +-(12..60) px across the dispersion (the candidate's own +-8 px are never
read); per row a sigma-clipped background from columns 9-40 px either side of each offset line; sums over the rows of
the wavelength bin [LO, HI] nm; the robust scatter (MAD) of those sums over offsets and over bins of the same length
along the trace is the empirical noise; the pipeline's err array over the same pixels gives the formal noise.
A row with one flagged (DO_NOT_USE) aperture pixel is scaled up by 7/6; a bin with >= 90% usable rows is scaled up by
rows/usable rows; otherwise it is dropped.
Signal: a reference star's measured 7-px sum over the same wavelength bin in the same exposure, scaled by
10^(-0.4 (m_cand - m_ref)) in F129 (same-SED approximation; a T dwarf's J peak is brighter than its F129 average).
Three predictions for N exposures of this kind: formal noise / sqrt(N); empirical noise / sqrt(N); and a floor case
where the empirical excess over the formal noise is common to all N exposures (sky-fixed contamination that dithers
do not average away): sqrt(excess^2 + formal^2 / N).
Usage: python -I pf_spec_snr.py <npz> <geom.csv> <wave.csv> <grism|prism> <ref_m_f129> <cand_x0> <cand_y0> <cand_m_f129>
       <n_exposures> <LO nm> <HI nm>"""
import sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd

npz, gcsv, wcsv, el = sys.argv[1:5]
mref, cx0, cy0, mc = map(float, sys.argv[5:9])
nexp = int(sys.argv[9]); LO, HI = float(sys.argv[10]), float(sys.argv[11])
D = np.load(npz)
bad = (D["dq"] & 1) != 0
d = D["data"].astype(float); d[bad] = np.nan
E = D["err"].astype(float); E[bad] = np.nan
G = pd.read_csv(gcsv); Wv = pd.read_csv(wcsv)
a, b = G.a[G.scatter <= 0.6].median(), G.b[G.scatter <= 0.6].median()
up = int((Wv.dchi2_down_minus_up > 0).sum()) > len(Wv) / 2
sign = 1 if up else -1
L0 = Wv.L0_up[Wv.dchi2_down_minus_up > 0].median() if up else Wv.L0_down[Wv.dchi2_down_minus_up < 0].median()
k = Wv.k_up[Wv.dchi2_down_minus_up > 0].median() if up else Wv.k_down[Wv.dchi2_down_minus_up < 0].median()
DT = pd.read_csv(f"pf/rti/Spectroscopy_Dispersion_WFI_{el}_dispersion.ecsv", comment="#")
lam_f = np.arange(700.0, 2001.0, 0.25)
Dtab = np.interp(lam_f, DT.iloc[:, 0].values, DT.iloc[:, 1].values)
Pf = np.concatenate([[0], np.cumsum(0.25 / Dtab[:-1])])
lam_at = lambda dy: np.interp(np.interp(L0, lam_f, Pf) + sign * dy * k, Pf, lam_f, left=np.nan, right=np.nan)
dys = np.arange(-1200, 1200)
lams = lam_at(dys)
rows_rel = dys[(lams >= LO) & (lams < HI)]
nb = len(rows_rel)
tr = dys[np.isfinite(lams)]  # whole tabulated trace


def aper(y, xc, d_):
    if y < 0 or y > 4087: return np.nan
    x1 = int(round(xc)) - 48
    if x1 < 0 or x1 + 97 > 4088: return np.nan
    row = d_[y, x1:x1 + 97]; cols = np.arange(x1, x1 + 97) - xc
    bgv = row[(abs(cols) > 8.5) & (abs(cols) <= 40) & np.isfinite(row)]
    if len(bgv) < 30: return np.nan
    m = np.median(bgv)
    for _ in range(3):
        s_ = 1.4826 * np.median(abs(bgv - m)); bgv = bgv[abs(bgv - m) < 3 * s_ + 1e-9]; m = np.median(bgv)
    v = row[abs(cols) < 3.5]; nf = int(np.isfinite(v).sum())
    return np.nan if nf < 6 else float(np.nansum(v - m) * 7 / nf)


def aper_err2(y, xc):
    if y < 0 or y > 4087: return np.nan
    xi = int(round(xc))
    if xi < 3 or xi > 4084: return np.nan
    v = E[y, xi - 3:xi + 4]; nf = int(np.isfinite(v).sum())
    return np.nan if nf < 6 else float(np.nansum(v ** 2) * 7 / nf)


def bin_sum(v):
    v = np.asarray(v, float); f = np.isfinite(v)
    return np.nan if f.sum() < 0.9 * len(v) else float(v[f].sum() * len(v) / f.sum())


offs = [o for o in range(-60, 61, 4) if abs(o) >= 12]
sums, ferr = [], []
for o in offs:
    ys = np.arange(tr.min(), tr.max() + 1)
    vals = np.array([aper(int(round(cy0 + y)), cx0 + a + o + b * y, d) for y in ys])
    e2 = np.array([aper_err2(int(round(cy0 + y)), cx0 + a + o + b * y) for y in ys])
    for s0 in range(0, len(ys) - nb + 1, nb):
        s_, e_ = bin_sum(vals[s0:s0 + nb]), bin_sum(e2[s0:s0 + nb])
        if np.isfinite(s_): sums.append(s_)
        if np.isfinite(e_): ferr.append(np.sqrt(e_))
sums = np.array(sums)
noise = 1.4826 * np.median(abs(sums - np.median(sums)))
ferr = float(np.median(ferr))
excess = np.sqrt(max(noise ** 2 - ferr ** 2, 0))
cl = G[G.scatter <= 0.6]
r = cl.iloc[(cl.m_f129 - mref).abs().argmin()]
ref = bin_sum([aper(int(round(r.y0 + y)), r.x0 + r.a + r.b * y, d) for y in rows_rel])
sig1 = ref * 10 ** (-0.4 * (mc - r.m_f129))
print(f"{el}: a {a:+.2f} px, b {b:+.4f}; wavelength {'increasing' if up else 'decreasing'} with +y, lam(y0) {L0:.0f} nm, k {k:.3f}; "
      f"bin {LO:.0f}-{HI:.0f} nm = {nb} rows")
print(f"noise per bin, one exposure: empirical {noise:.3f} DN/s (MAD over {len(sums)} offset-aperture bins, median {np.median(sums):+.3f}); "
      f"formal {ferr:.3f}; ratio {noise / ferr:.2f}; excess {excess:.3f}")
print(f"reference star F129 {r.m_f129:.2f}: {ref:.1f} DN/s in the bin")
print(f"predicted F129 {mc:.2f}: {sig1:.3f} DN/s; S/N per bin for {nexp} exposures: formal {sig1 / ferr * np.sqrt(nexp):.1f}, "
      f"empirical {sig1 / noise * np.sqrt(nexp):.1f}, excess-as-floor {sig1 / np.sqrt(excess ** 2 + ferr ** 2 / nexp):.1f}")

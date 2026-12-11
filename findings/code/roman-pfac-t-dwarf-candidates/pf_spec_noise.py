"""Pilot noise decomposition (pf/PLAN.md "SPECTRA", step 3). Blank apertures (7 px across the dispersion, local
background from 9-40 px either side, per row) along lines on a grid of sky positions, in several exposures of one
detector: a set taken at the same pointing as the reference exposure, and optionally one exposure at another dither
position on the same detector. The 26 candidates' traces are excluded (no line within 20 px across the dispersion of a
candidate's predicted trace where the rows overlap, in any exposure used; positions from pf/spec_cov.csv).
Per aperture-bin p (NB consecutive rows) and exposure e: background-subtracted sum s[p, e], winsorized at the median
+- 5 MAD-sigma of each exposure. From covariances between exposures (Pearson, over p):
  total     = per-exposure variance (median over exposures);
  coherent  = mean covariance between pairs of same-pointing exposures (sky-fixed + detector-fixed);
  random    = total - coherent;
  sky-fixed = mean covariance between the dithered exposure and each same-pointing exposure at the same sky positions,
              after registering the dithered image on the reference image tile by tile (cross-correlation of
              background-filtered cutouts); detector-fixed = coherent - sky-fixed.
Null: the same covariances with the dithered lines shifted to other lines (30 shifts) give the baseline and its spread.
Core (MAD) variant, for the typical aperture: total = median MAD-sigma per exposure; random = MAD-sigma of pair
differences / sqrt 2; coherent = sqrt(total^2 - random^2), split into sky- and detector-fixed by the Pearson fraction.
Reference signal: a clean star near F129 17 in the reference exposure (its own measured offset), summed over the NB rows
centred on 1250 nm and over 1200-1300 nm. --out=<json> writes every number printed.
Usage: python -I pf_spec_noise.py <grism|prism> <SCA> <ref geom.csv> <ref wave.csv> <NB rows> <ref npz:wcs>
       <same npz:wcs,npz:wcs,...> [<dith npz:wcs> <dith geom.csv>]"""
import os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf
from scipy.ndimage import median_filter
from scipy.signal import correlate

import json
OUT = [x for x in sys.argv if x.startswith("--out=")]
sys.argv = [x for x in sys.argv if not x.startswith("--out=")]
OUT = OUT[0][6:] if OUT else None
el, sca, gcsv, wcsv = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
NB = int(sys.argv[5])
REF = sys.argv[6].split(":")
SAME = [s.split(":") for s in sys.argv[7].split(",")]
DITH = sys.argv[8].split(":") if len(sys.argv) > 8 else None
DGEOM = sys.argv[9] if len(sys.argv) > 9 else None
mad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))

G = pd.read_csv(gcsv); Wv = pd.read_csv(wcsv)
cl = G[(G.scatter <= 0.6) & (~G.clipped)]
a, b = cl.a.median(), cl.b.median()
up = int((Wv.dchi2_down_minus_up > 0).sum()) > len(Wv) / 2
sign = 1 if up else -1
L0 = Wv.L0_up[Wv.dchi2_down_minus_up > 0].median() if up else Wv.L0_down[Wv.dchi2_down_minus_up < 0].median()
k = Wv.k_up[Wv.dchi2_down_minus_up > 0].median() if up else Wv.k_down[Wv.dchi2_down_minus_up < 0].median()
DT = pd.read_csv(f"pf/rti/Spectroscopy_Dispersion_WFI_{el}_dispersion.ecsv", comment="#")
lam_f = np.arange(700.0, 2001.0, 0.25)
Dtab = np.interp(lam_f, DT.iloc[:, 0].values, DT.iloc[:, 1].values)
Pf = np.concatenate([[0], np.cumsum(0.25 / Dtab[:-1])])
lam_at = lambda dy: np.interp(np.interp(L0, lam_f, Pf) + sign * dy * k, Pf, lam_f, left=np.nan, right=np.nan)
BE = pd.read_csv(f"pf/rti/Spectroscopy_BandEdges_WFI_{el}_edge_wavelengths.ecsv", comment="#")
blue, red = BE[BE.SCA == sca].iloc[0, 1], BE[BE.SCA == sca].iloc[0, 2]
dys_all = np.arange(-1500, 1500)
lam_all = lam_at(dys_all)
dys = dys_all[(lam_all >= blue) & (lam_all <= red)]  # trace rows between the band edges, relative to the undispersed row
TL = dys.max() - dys.min() + 1
lam_tr = lam_at(dys)
COV = pd.read_csv("pf/spec_cov.csv")


def load(npz):
    D = np.load(npz); bad = (D["dq"] & 1) != 0
    d = D["data"].astype(np.float32); d[bad] = np.nan
    return d


def wcs(path):
    with asdf.open(path) as af:
        return af.tree["roman"]["wcs_l2"]


def line_sums(dd, x0, y0, a_, dyoff=0.0):
    rows = np.round(y0 + dyoff + dys).astype(int)
    xc = x0 + a_ + b * dys
    out = np.full(len(dys), np.nan)
    ok = (rows >= 0) & (rows < 4088) & (np.round(xc) - 48 >= 0) & (np.round(xc) + 48 < 4088)
    if not ok.any(): return out
    r_, xc_ = rows[ok], xc[ok]
    X = (np.round(xc_).astype(int) - 48)[:, None] + np.arange(97)[None, :]
    V = dd[r_[:, None], X].astype(float); C = X - xc_[:, None]
    B = np.where((np.abs(C) > 8.5) & (np.abs(C) <= 40), V, np.nan)
    m = np.nanmedian(B, 1)
    for _ in range(3):
        s = 1.4826 * np.nanmedian(np.abs(B - m[:, None]), 1)
        B = np.where(np.abs(B - m[:, None]) < 3 * s[:, None] + 1e-9, B, np.nan)
        m = np.nanmedian(B, 1)
    A = np.where(np.abs(C) < 3.5, V - m[:, None], np.nan)
    nf = np.isfinite(A).sum(1)
    s = np.nansum(A, 1) * 7 / np.maximum(nf, 1)
    s[(nf < 6) | (np.isfinite(B).sum(1) < 30)] = np.nan
    out[ok] = s
    return out


def bins(v):
    n = len(v) // NB; v = v[:n * NB].reshape(n, NB); f = np.isfinite(v)
    s = np.where(f, v, 0).sum(1) * NB / np.maximum(f.sum(1), 1)
    s[f.sum(1) < 0.9 * NB] = np.nan
    return s


def excluded(wcs_path, X0, Y0):
    """True for lines (undispersed points X0, Y0 in this exposure) near any candidate's trace in this exposure."""
    C = COV[COV.wcs_file == os.path.basename(wcs_path)]
    ex = np.zeros(len(X0), bool)
    for c in C.itertuples():
        ex |= (np.abs(X0 - c.x) < 20) & (np.abs(Y0 - c.y) < TL)
    return ex


wr = wcs(REF[1])
xs = np.arange(160, 3930, 23.0)
ys = np.arange(-dys.min() + 5, 4083 - dys.max(), TL)
GX, GY = [v.ravel() for v in np.meshgrid(xs, ys)]
RA, DE = wr(GX, GY)
keep = ~excluded(REF[1], GX, GY)
frames = []  # (label, npz, wcs path, x0, y0)
for npz, wp in [REF] + SAME:
    X0, Y0 = wcs(wp).invert(RA, DE, with_bounding_box=False) if wp != REF[1] else (GX, GY)
    keep &= ~excluded(wp, X0, Y0)
    frames.append((os.path.basename(npz)[:-4], npz, X0, Y0))
dA = dY = 0.0
if DITH:
    wd = wcs(DITH[1]); XD, YD = wd.invert(RA, DE, with_bounding_box=False)
    keep &= ~excluded(DITH[1], XD, YD)
    keep &= (XD + a > 60) & (XD + a < 4028) & (YD + dys.min() >= 0) & (YD + dys.max() < 4088)
    # tile registration: reference cutout vs dithered cutout at the WCS-predicted place; background-filtered (minus a
    # 31-px running median along x); normalised cross-correlation over +-WX px (x) and +-WY px (y); tiles whose peak is
    # within 2 px of the window edge are rejected (bounds, not measurements). Along the dispersion the peak is a ridge.
    WX, WY = (60, 60) if el == "prism" else (80, 160)
    dref, ddit = load(REF[0]), load(DITH[0])
    filt = lambda c: np.nan_to_num(c - median_filter(np.nan_to_num(c, nan=np.nanmedian(c)), size=(1, 31)))
    tiles = []
    for txc in np.arange(300, 3800, 500.0):
        for tyc in np.arange(450, 3650, 600.0):
            ra_, de_ = wr(txc, tyc); xd_, yd_ = wd.invert(ra_, de_, with_bounding_box=False)
            if not (200 < xd_ < 3880 and 380 < yd_ < 3700): continue
            Rc = filt(dref[int(tyc) - 300:int(tyc) + 300, int(txc) - 150:int(txc) + 150])
            xi, yi = int(round(xd_)), int(round(yd_))
            Dc = filt(ddit[yi - 300 - WY:yi + 300 + WY, xi - 150 - WX:xi + 150 + WX])
            Rc = np.clip(Rc, -5 * mad(Rc), 20 * mad(Rc)); Dc = np.clip(Dc, -5 * mad(Dc), 20 * mad(Dc))
            if Rc.shape != (600, 300) or Dc.shape != (600 + 2 * WY, 300 + 2 * WX): continue
            cc = correlate((Dc - Dc.mean()) / Dc.std(), (Rc - Rc.mean()) / Rc.std(), mode="valid", method="fft")
            iy, ix = np.unravel_index(np.argmax(cc), cc.shape); sy, sx = iy - WY, ix - WX
            if abs(sx) > WX - 2 or abs(sy) > WY - 2: continue
            r_ = np.corrcoef(Rc.ravel(), Dc[WY + sy:WY + sy + 600, WX + sx:WX + sx + 300].ravel())[0, 1]
            tiles.append((txc, tyc, r_, sx + (xi - xd_), sy + (yi - yd_)))
    T = pd.DataFrame(tiles, columns=["x", "y", "corr", "dx", "dy"])
    print("registration tiles (reference x, y; peak corr; shift of the dithered image from the WCS prediction):")
    print(T.round(2).to_string(index=False))
    T = T[T["corr"] > 0.1]
    dA, dY = T.dx.median(), T.dy.median()
    print(f"registration: dx {dA:+.2f} (MAD {mad(T.dx.values):.2f}), dy {dY:+.2f} (MAD {mad(T.dy.values):.2f}) px from {len(T)} tiles")
    del dref, ddit
print(f"{el} SCA{sca}: trace {dys.min()}..{dys.max()} rows ({blue:.0f}-{red:.0f} nm), bins of {NB} rows "
      f"(~{NB * np.median(np.abs(np.diff(lam_tr))):.0f} nm at mid-trace); {keep.sum()} of {len(keep)} lines kept")
S = []
for lab, npz, X0, Y0 in frames:
    dd = load(npz)
    S.append(np.array([bins(line_sums(dd, X0[i], Y0[i], a)) for i in np.where(keep)[0]]).ravel())
    del dd
S = np.array(S)  # (n_same + 1, n_bins)
good = np.isfinite(S).all(0)
S = S[:, good]
n = S.shape[0]
wins = lambda v: np.clip(v, np.median(v) - 5 * mad(v), np.median(v) + 5 * mad(v))
Sw = np.array([wins(s) for s in S])
CM = np.cov(Sw)
v_tot = np.median(np.diag(CM))
v_coh = np.mean([CM[i, j] for i in range(n) for j in range(i + 1, n)])
print(f"same pointing: {n} exposures x {S.shape[1]} aperture-bins; per-exposure total {np.sqrt(v_tot):.3f} DN/s "
      f"(MAD-sigma {np.median([mad(s) for s in S]):.3f}); coherent {np.sign(v_coh) * np.sqrt(abs(v_coh)):+.3f}; "
      f"random {np.sqrt(max(v_tot - v_coh, 0)):.3f}; pair correlations {np.round([CM[i, j] / np.sqrt(CM[i, i] * CM[j, j]) for i in range(n) for j in range(i + 1, n)], 3)}")
core_tot = float(np.median([mad(s) for s in S]))
core_rand = float(np.median([mad((S[i] - S[j]) / np.sqrt(2)) for i in range(n) for j in range(i + 1, n)]))
core_coh = float(np.sqrt(max(core_tot ** 2 - core_rand ** 2, 0)))
res = dict(element=el, sca=sca, NB=NB, n_same=n, n_bins=int(S.shape[1]), pearson_total=float(np.sqrt(v_tot)),
           pearson_coherent=float(np.sqrt(max(v_coh, 0))), pearson_random=float(np.sqrt(max(v_tot - v_coh, 0))),
           core_total=core_tot, core_random=core_rand, core_coherent=core_coh, sky_fraction=None)
print(f"core (MAD): total {core_tot:.3f}, random {core_rand:.3f}, coherent {core_coh:.3f}")
# reference signal
ref_e = load(REF[0])
lam_r = lam_at(dys)
j0 = int(np.nanargmin(np.abs(lam_r - 1250)))
rows_b = dys[j0 - NB // 2:j0 - NB // 2 + NB]
rows_100 = dys[(lam_r >= 1200) & (lam_r < 1300)]
st = cl.iloc[int((cl.m_f129 - 17).abs().values.argmin())]
def star_sum(rows):
    rr = np.round(st.y0 + rows).astype(int); xc = st.x0 + st.a + st.b * rows
    out = []
    for y_, x_ in zip(rr, xc):
        x1 = int(round(x_)) - 48; row = ref_e[y_, x1:x1 + 97].astype(float); cols = np.arange(x1, x1 + 97) - x_
        bg = row[(np.abs(cols) > 8.5) & (np.abs(cols) <= 40) & np.isfinite(row)]
        m = np.median(bg)
        for _ in range(3):
            s_ = 1.4826 * np.median(np.abs(bg - m)); bg = bg[np.abs(bg - m) < 3 * s_ + 1e-9]; m = np.median(bg)
        v = row[np.abs(cols) < 3.5]; nf = np.isfinite(v).sum()
        out.append(np.nansum(v - m) * 7 / nf if nf >= 6 else np.nan)
    out = np.array(out); f = np.isfinite(out)
    return float(out[f].sum() * len(out) / f.sum())
res.update(ref_m_f129=float(st.m_f129), ref_x0=float(st.x0), ref_y0=float(st.y0), ref_signal_bin=star_sum(rows_b),
           ref_signal_1200_1300=star_sum(rows_100), rows_1200_1300=int(len(rows_100)))
del ref_e
print(f"reference star F129 {st.m_f129:.2f} at ({st.x0:.0f}, {st.y0:.0f}): {res['ref_signal_bin']:.1f} DN/s in the {NB}-row bin at 1250 nm, "
      f"{res['ref_signal_1200_1300']:.1f} in 1200-1300 nm ({len(rows_100)} rows)")
if DITH:
    dd = load(DITH[0])
    SD = np.array([bins(line_sums(dd, XD[i], YD[i], a + dA, dY)) for i in np.where(keep)[0]]).ravel()[good]
    del dd
    f = np.isfinite(SD)
    u = wins(SD[f]); V = Sw[:, f]
    cov_e = lambda uu, VV: np.mean([np.cov(uu, vv)[0, 1] for vv in VV])
    c_sky = cov_e(u, V)
    nbl = len(dys) // NB
    nulls = []
    for kk in range(1, 31):
        sh = np.roll(np.arange(S.shape[1]), (3 + 5 * kk) * nbl)  # whole lines, 8..153 lines away
        g2 = np.isfinite(SD[sh])
        nulls.append(cov_e(wins(SD[sh][g2]), Sw[:, g2]))
    nulls = np.array(nulls)
    print(f"dithered: {f.sum()} aperture-bins; total {np.sqrt(np.var(u)):.3f}; mean covariance with the same-pointing exposures "
          f"{c_sky:+.4f} (null: {np.nanmean(nulls):+.4f} +- {np.nanstd(nulls):.4f}) -> sky-fixed {np.sign(c_sky - np.nanmean(nulls)) * np.sqrt(abs(c_sky - np.nanmean(nulls))):+.3f}, "
          f"detector-fixed {np.sqrt(max(v_coh - (c_sky - np.nanmean(nulls)), 0)):.3f}; corr with the same-pointing mean {np.corrcoef(u, Sw[:, f].mean(0))[0, 1]:+.3f}")
    fs = float(np.clip((c_sky - np.nanmean(nulls)) / v_coh, 0, 1))
    res.update(sky_fraction=fs, sky_cov=float(c_sky), null_mean=float(np.nanmean(nulls)), null_std=float(np.nanstd(nulls)),
               dith_corr=float(np.corrcoef(u, Sw[:, f].mean(0))[0, 1]), reg_dx=float(dA), reg_dy=float(dY))
    print(f"sky-fixed fraction of the coherent variance {fs:.3f}: core sky {core_coh * np.sqrt(fs):.3f}, core detector {core_coh * np.sqrt(1 - fs):.3f}")
if OUT:
    json.dump(res, open(OUT, "w"), indent=1); print("wrote", OUT)

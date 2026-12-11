"""Wavelength direction, zero point and dispersion of one spectral detector-exposure from clean bright stars (pilot;
pf/PLAN.md "SPECTRA"). For each star of <geom.csv> (from pf_spec_geom.py) with centroid scatter <= SCAT px, sums a 7-px
aperture along its fitted trace (x = x0 + a + b (y - y0)) after a sigma-clipped per-row background, and fits
    counts(y) = K * Aeff(lam(y)) * f_nu(lam) / lam * dlam/dy
with lam(y) from the tabulated dispersion curve (pf/rti/..._dispersion.ecsv, nm/px at the field centre) scaled by a free
factor k: P(lam) = int dlam / (k D_tab(lam)), lam(y) = P^-1(P(L0) + sign (y - y0)); Aeff the detector's pre-launch
effective area column (pf/rti/Roman_effarea_v8_SCAnn_20240301.ecsv) and f_nu
interpolated in log-log through the star's F106, F129, F158, F184 catalogue magnitudes; K is solved linearly, (L0, D) on a
grid, for sign = +1 (wavelength increasing with y) and -1. L0 is the wavelength at the undispersed row y0. Reported D is
k times the table's dispersion at 1300 nm.
Usage: python -I pf_spec_wave.py <npz> <geom.csv> <column: Grism_1stOrder|Prism> <SCA number> <out_prefix> [SCAT=0.5]
       [k grid: start stop step] [L0 grid: start stop step, nm] [YHALF=900]"""
import sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

npz, gcsv, col, sca, out = sys.argv[1:6]
SCAT = float(sys.argv[6]) if len(sys.argv) > 6 else 0.5
kg = np.arange(*map(float, sys.argv[7:10])) if len(sys.argv) > 9 else np.arange(0.88, 1.12, 0.005)
Lg = np.arange(*map(float, sys.argv[10:13])) if len(sys.argv) > 12 else np.arange(1300, 1700, 1.0)
YHALF = int(sys.argv[13]) if len(sys.argv) > 13 else 900
el = "grism" if col.startswith("Grism") else "prism"
DT = pd.read_csv(f"pf/rti/Spectroscopy_Dispersion_WFI_{el}_dispersion.ecsv", comment="#")
lam_f = np.arange(700.0, 2001.0, 0.25)
Dtab = np.interp(lam_f, DT.iloc[:, 0].values, DT.iloc[:, 1].values)  # flat extrapolation beyond the table
Pf = np.concatenate([[0], np.cumsum(0.25 / Dtab[:-1])])  # pixels from 700 nm at k = 1
D1300 = float(np.interp(1300, lam_f, Dtab))


def lam_of(y, y0, L0, k, sign):
    p = np.interp(L0, lam_f, Pf) / k + sign * (y - y0)
    return np.interp(p * k, Pf, lam_f, left=np.nan, right=np.nan), np.interp(np.interp(p * k, Pf, lam_f), lam_f, Dtab) * k
T = pd.read_csv(f"pf/rti/Roman_effarea_v8_SCA{int(sca):02d}_20240301.ecsv", comment="#", skipinitialspace=True)
wl_tab, A_tab = T.Wave.values * 1000, T[col].values  # nm, m2
PIV = {"m_f106": 1056.0, "m_f129": 1290.0, "m_f158": 1577.0, "m_f184": 1837.0}  # nm, approximate pivots
D = np.load(npz)
d = D["data"].astype(float)
d[(D["dq"] & 1) != 0] = np.nan
G = pd.read_csv(gcsv)
G = G[(G.scatter <= SCAT) & (~G.clipped)].reset_index(drop=True)
res, figs = [], []
for r in G.itertuples():
    yy = np.arange(max(0, int(r.y0) - YHALF), min(4088, int(r.y0) + YHALF))
    prof, ok = np.full(len(yy), np.nan), np.zeros(len(yy), bool)
    for i, y in enumerate(yy):
        xc = r.x0 + r.a + r.b * (y - r.y0)
        x1 = int(round(xc)) - 40
        if x1 < 0 or x1 + 81 > 4088: continue
        row = d[y, x1:x1 + 81]
        cols = np.arange(x1, x1 + 81) - xc
        bgv = row[(abs(cols) > 8) & np.isfinite(row)]
        if len(bgv) < 30: continue
        m = np.median(bgv)
        for _ in range(3):
            s_ = 1.4826 * np.median(abs(bgv - m)); bgv = bgv[abs(bgv - m) < 3 * s_ + 1e-9]; m = np.median(bgv)
        ap = abs(cols) < 3.5  # 7 px
        if np.isfinite(row[ap]).sum() < 7: continue
        prof[i] = np.nansum(row[ap] - m); ok[i] = True
    mags = {"m_f106": r.m_f106, "m_f129": r.m_f129, "m_f158": r.m_f158, "m_f184": r.m_f184}  # catalogue magnitudes (geom csv)
    lp = np.array([PIV[k] for k in PIV]); fv = np.array([10 ** (-0.4 * mags[k]) for k in PIV])
    good = np.isfinite(fv) & (fv > 0)
    if good.sum() < 3: continue
    lnf = lambda lam: np.interp(np.log(lam), np.log(lp[good]), np.log(fv[good]))
    sig = 1.4826 * np.nanmedian(abs(np.diff(prof[ok]))) / np.sqrt(2)  # noise per row from first differences
    best = {}
    for sign in (+1, -1):
        bb = (np.inf, None)
        for Dd in kg:
            lam, dl = lam_of(yy[None, :], r.y0, Lg[:, None], Dd, sign)
            A = np.nan_to_num(np.interp(lam, wl_tab, A_tab, left=0, right=0))
            model = np.nan_to_num(A * np.exp(lnf(np.clip(np.nan_to_num(lam, nan=1000), 700, 2000))) / lam * dl)
            mm = model[:, ok]; pp = prof[ok]
            K = (mm * pp).sum(1) / np.maximum((mm * mm).sum(1), 1e-30)
            chi = ((pp - K[:, None] * mm) ** 2).sum(1) / sig ** 2
            chi = np.where(np.isfinite(chi), chi, np.inf); j = np.argmin(chi)
            if chi[j] < bb[0]: bb = (chi[j], (Lg[j], Dd, K[j]))
        best[sign] = bb
    if best[1][1] is None or best[-1][1] is None: continue
    (cp, (Lp, Dp, Kp)), (cm, (Lm, Dm, Km)) = best[1], best[-1]
    res.append(dict(m_f129=r.m_f129, x0=r.x0, y0=r.y0, n=int(ok.sum()), chi2_up=round(cp, 1), L0_up=Lp, k_up=round(Dp, 3),
                    D_up=round(Dp * D1300, 3), chi2_down=round(cm, 1), L0_down=Lm, k_down=round(Dm, 3),
                    dchi2_down_minus_up=round(cm - cp, 1)))
    lnf = (lambda lp_, g_, fv_: (lambda lam: np.interp(np.log(lam), np.log(lp_[g_]), np.log(fv_[g_]))))(lp, good, fv)
    figs.append((r, yy, prof, ok, lnf, (Lp, Dp, Kp), (Lm, Dm, Km)))
R = pd.DataFrame(res)
R.to_csv(out + "_wave.csv", index=False)
print(R.to_string(index=False))
mad = lambda v: 1.4826 * np.median(abs(v - np.median(v)))
print(f"\n{len(R)} stars; wavelength increasing with +y preferred by {int((R.dchi2_down_minus_up > 0).sum())} of {len(R)} "
      f"(median dchi2 {R.dchi2_down_minus_up.median():.0f}); +y solution: L0 at y0 median {R.L0_up.median():.1f} nm (MAD {mad(R.L0_up):.1f}), "
      f"k median {R.k_up.median():.3f} (MAD {mad(R.k_up):.3f}), i.e. D(1300 nm) {R.D_up.median():.3f} nm/px")
fig, axs = plt.subplots(len(figs), 1, figsize=(9, 2.2 * len(figs)))
for ax, (r, yy, prof, ok, lnf, up, dn) in zip(np.atleast_1d(axs), figs):
    ax.plot(yy[ok] - r.y0, prof[ok], "k-", lw=0.5)
    for (L0, Dd, K), sgn, c in ((up, 1, "r"), (dn, -1, "b")):
        lam, dl = lam_of(yy, r.y0, L0, Dd, sgn)
        mod = np.nan_to_num(np.interp(lam, wl_tab, A_tab, left=0, right=0) * np.exp(lnf(np.clip(np.nan_to_num(lam, nan=1000), 700, 2000))) / lam * dl)
        ax.plot(yy - r.y0, K * mod, c + "-", lw=0.8)
    ax.set_title(f"F129 {r.m_f129:.2f} at ({r.x0:.0f},{r.y0:.0f}); red = lambda up (+y), blue = lambda down", fontsize=7)
    ax.tick_params(labelsize=6)
fig.tight_layout(); fig.savefig(out + "_wave.png", dpi=80)

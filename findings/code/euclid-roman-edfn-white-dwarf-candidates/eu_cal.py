"""Astrometric calibration onto one extragalactic frame (galaxies = stationary references), per eu/PLAN.md.
1. Euclid: choose the reference stack (most VIS detections); align every other stack to it with a degree-2 polynomial in
   the tangent plane fitted to compact galaxies (3-sigma clipping).
2. Roman: per exposure x detector, fit a cubic (x, y) -> tangent plane to the same galaxies (windowed centroids),
   after an initial match on the pipeline RA/Dec. Transform every detection.
Outputs: <out>/euc_aligned.parquet, <out>/rom_det.parquet, <out>/cal_log.csv (per-frame fit stats), printed summary.
Usage: python -I eu_cal.py <ecat_dir> <roman_cat.parquet> <outdir> <ra0> <dec0>"""
import sys, glob, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree

edir, rfile, out, RA0, DE0 = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
os.makedirs(out, exist_ok=True)
AS = 3600.0
d2r = np.pi / 180

def tan(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); a0, d0 = RA0 * d2r, DE0 * d2r
    c = np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - a0)
    xi = np.cos(dec) * np.sin(ra - a0) / c; eta = (np.sin(dec) * np.cos(d0) - np.cos(dec) * np.sin(d0) * np.cos(ra - a0)) / c
    return np.degrees(xi) * AS, np.degrees(eta) * AS  # arcsec

def design(u, v, deg):
    return np.column_stack([u ** i * v ** j for i in range(deg + 1) for j in range(deg + 1 - i)])

def fit(u, v, tx, ty, deg, nit=4, ks=3.0):
    """Least squares (u,v)->(tx,ty) with iterative clipping; u,v normalised internally. Returns predictor, mask, rms."""
    mu, su, mv, sv = u.mean(), u.std() + 1e-9, v.mean(), v.std() + 1e-9
    A = design((u - mu) / su, (v - mv) / sv, deg); m = np.ones(len(u), bool)
    for _ in range(nit):
        cx = np.linalg.lstsq(A[m], tx[m], rcond=None)[0]; cy = np.linalg.lstsq(A[m], ty[m], rcond=None)[0]
        r = np.hypot(A @ cx - tx, A @ cy - ty); s = np.median(r[m]) / 1.1774 + 1e-6  # Rayleigh median -> per-axis sigma
        m = r < (ks + 0.5) * s  # 2-D radius cut (3.5 sigma keeps ~99.8% of a Rayleigh distribution)
    pred = lambda uu, vv: (design((uu - mu) / su, (vv - mv) / sv, deg) @ cx, design((uu - mu) / su, (vv - mv) / sv, deg) @ cy)
    rx, ry = A[m] @ cx - tx[m], A[m] @ cy - ty[m]
    return pred, m, float(np.sqrt(0.5 * (np.mean(rx ** 2) + np.mean(ry ** 2))))

# ---------------- Euclid ----------------
E = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(edir, "*.parquet")))], ignore_index=True)
E["xi"], E["eta"] = tan(E.right_ascension.values, E.declination.values)
E["mvis"] = np.where(E.flux_vis_psf > 0, -2.5 * np.log10(E.flux_vis_psf.clip(lower=1e-9)) + 23.9, np.nan)
E["snvis"] = E.flux_vis_psf / E.fluxerr_vis_psf
good = (E.spurious_flag == 0) & (E.det_quality_flag == 0)
E["galref"] = good & (E.vis_det == 1) & (E.point_like_prob < 0.02) & (E.snvis > 25) & (E.segmentation_area < 400) & (E.ellipticity < 0.5)
cnt = E[E.vis_det == 1].groupby("stack").size()
ref = cnt.idxmax(); print("reference stack", ref, "VIS detections", int(cnt.max()), "epoch", float(E[E["stack"] == ref].mjd_mean.iloc[0]))
Rf = E[(E["stack"] == ref) & E.galref]; tR = cKDTree(np.c_[Rf.xi, Rf.eta])
log = []
E["xa"], E["ya"] = np.nan, np.nan
for s, g in E.groupby("stack"):
    G = g[g.galref]
    d, j = tR.query(np.c_[G.xi, G.eta], distance_upper_bound=0.3)
    ok = np.isfinite(d)
    if s == ref:
        E.loc[g.index, "xa"], E.loc[g.index, "ya"] = g.xi, g.eta; log.append(dict(frame=s, kind="euclid", n=int(ok.sum()), rms=0.0)); continue
    pred, m, rms = fit(G.xi.values[ok], G.eta.values[ok], Rf.xi.values[j[ok]], Rf.eta.values[j[ok]], 2)
    xa, ya = pred(g.xi.values, g.eta.values)
    E.loc[g.index, "xa"], E.loc[g.index, "ya"] = xa, ya
    log.append(dict(frame=s, kind="euclid", n=int(m.sum()), rms=rms, mjd=float(g.mjd_mean.iloc[0])))
    print(f"euclid {s}: {m.sum()} galaxies, rms {rms * 1000:.1f} mas", flush=True)
keepE = ["object_id", "stack", "purpose", "mjd_mean", "xa", "ya", "right_ascension", "declination", "vis_det", "mvis", "snvis",
         "flux_y_templfit", "fluxerr_y_templfit", "flux_j_templfit", "fluxerr_j_templfit", "flux_h_templfit", "fluxerr_h_templfit",
         "point_like_prob", "spurious_flag", "det_quality_flag", "flag_vis", "deblended_flag", "blended_prob", "segmentation_area",
         "ellipticity", "fwhm", "gaia_id", "galref"]
E[keepE].to_parquet(os.path.join(out, "euc_aligned.parquet"), index=False)

# ---------------- Roman ----------------
import pyarrow.parquet as pq
RCOLS = ["label", "x_centroid_win", "y_centroid_win", "ra_centroid_win", "dec_centroid_win", "psf_flux", "psf_flux_err",
         "is_extended", "sharpness", "fwhm", "ellipticity", "segment_area", "nn_distance", "image_flags", "warning_flags",
         "psf_flags", "psf_gof", "visit", "exp", "det", "filt", "start", "exptime"]
R = pq.read_table(rfile, columns=RCOLS, read_dictionary=["visit", "exp", "det", "filt", "start"]).to_pandas()
st = pd.Series(R.start.cat.categories)
mjd = dict(zip(st, pd.to_datetime(st).map(lambda x: x.to_julian_date() - 2400000.5)))
R["t"] = R.start.map(mjd).astype(float) + R.exptime / 2 / 86400
R["xi0"], R["eta0"] = tan(R.ra_centroid_win.values, R.dec_centroid_win.values)
R["mag"] = np.where(R.psf_flux > 0, -2.5 * np.log10(R.psf_flux.clip(lower=1e-9)) + 31.4, np.nan)  # nJy -> AB
R["sn"] = R.psf_flux / R.psf_flux_err
Rref = Rf  # galaxies from the reference Euclid stack
parts = []
for (v, e, det), g in R.groupby(["visit", "exp", "det"], observed=True):
    cand = g[(g.is_extended == 1) & (g.sn > 20) & (g.image_flags == 0)]
    if len(cand) < 40: continue
    d, j = tR.query(np.c_[cand.xi0, cand.eta0], distance_upper_bound=1.5)
    ok = np.isfinite(d)
    if ok.sum() < 30: continue
    dx0 = np.median(Rref.xi.values[j[ok]] - cand.xi0.values[ok]); dy0 = np.median(Rref.eta.values[j[ok]] - cand.eta0.values[ok])
    d, j = tR.query(np.c_[cand.xi0 + dx0, cand.eta0 + dy0], distance_upper_bound=0.35)
    ok = np.isfinite(d)
    if ok.sum() < 30: continue
    pred, m, rms = fit(cand.x_centroid_win.values[ok], cand.y_centroid_win.values[ok], Rref.xi.values[j[ok]], Rref.eta.values[j[ok]], 3)
    xa, ya = pred(g.x_centroid_win.values, g.y_centroid_win.values)
    h = g[["label", "visit", "exp", "det", "filt", "t", "mag", "sn", "is_extended", "sharpness", "fwhm", "ellipticity",
           "segment_area", "nn_distance", "image_flags", "warning_flags", "psf_flags", "psf_gof", "ra_centroid_win", "dec_centroid_win"]].copy()
    h["xa"], h["ya"] = xa, ya
    parts.append(h)
    log.append(dict(frame=f"{v}_{e}_{det}", kind="roman", filt=g.filt.iloc[0], n=int(m.sum()), rms=rms, mjd=float(g.t.mean()),
                    shift=float(np.hypot(dx0, dy0))))
D = pd.concat(parts, ignore_index=True)
for c in ["xa", "ya", "t"]: D[c] = D[c].astype("float64")
D.to_parquet(os.path.join(out, "rom_det.parquet"), index=False)
L = pd.DataFrame(log); L.to_csv(os.path.join(out, "cal_log.csv"), index=False)
r = L[L.kind == "roman"]
print(f"roman frames calibrated {len(r)}; galaxies per frame median {r.n.median():.0f}; rms mas median {1000 * r.rms.median():.1f} "
      f"(p90 {1000 * r.rms.quantile(0.9):.1f}); initial WCS shift median {1000 * r['shift'].median():.0f} mas")
print(r.groupby("filt").rms.median().mul(1000).round(1).to_dict())
print("detections", len(D))

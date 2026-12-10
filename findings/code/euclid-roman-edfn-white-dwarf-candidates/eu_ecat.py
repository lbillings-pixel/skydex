"""Download Euclid DR1 MER per-stack FINAL-CAT FITS files for given tiles one at a time, keep a column subset,
tag each row with its stack's epoch, write one parquet per file, and delete the FITS.
Usage: python -I eu_ecat.py <tiles_xxx.csv> <outdir> <tileid> [<tileid> ...]"""
import sys, os, time, urllib.request, numpy as np, pandas as pd
from astropy.io import fits

B = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/catalogs/MER_FINAL_CATALOG/"
tf, outdir, tiles = sys.argv[1], sys.argv[2], sys.argv[3:]
COLS = ["OBJECT_ID", "RIGHT_ASCENSION", "DECLINATION", "RIGHT_ASCENSION_PSF_FITTING", "DECLINATION_PSF_FITTING", "VIS_DET",
        "FLUX_VIS_PSF", "FLUXERR_VIS_PSF", "FLUX_Y_TEMPLFIT", "FLUXERR_Y_TEMPLFIT", "FLUX_J_TEMPLFIT", "FLUXERR_J_TEMPLFIT",
        "FLUX_H_TEMPLFIT", "FLUXERR_H_TEMPLFIT", "FLUX_DETECTION_TOTAL", "FLUXERR_DETECTION_TOTAL",
        "FLAG_VIS", "FLAG_Y", "FLAG_J", "FLAG_H", "DEBLENDED_FLAG", "BLENDED_PROB", "VARIABLE_FLAG", "BINARY_FLAG",
        "POINT_LIKE_PROB", "EXTENDED_PROB", "SPURIOUS_FLAG", "SPURIOUS_PROB", "MAG_STARGAL_SEP", "DET_QUALITY_FLAG",
        "MUMAX_MINUS_MAG", "SEGMENTATION_AREA", "SEMIMAJOR_AXIS", "ELLIPTICITY", "KRON_RADIUS", "FWHM", "GAIA_ID", "GAIA_MATCH_QUALITY"]
R = pd.read_csv(tf, dtype={"tile": str})
R = R[R.tile.isin(tiles)]
os.makedirs(outdir, exist_ok=True); tmp = os.path.join(outdir, "_tmp.fits")
print(f"{len(R)} files", flush=True)
for i, r in enumerate(R.itertuples()):
    out = os.path.join(outdir, f"{r.tile}_{r.file.split('-')[2].split('_')[0]}.parquet")
    if os.path.exists(out): continue
    t0 = time.time()
    for attempt in range(4):
        try:
            urllib.request.urlretrieve(B + f"{r.tile}/{r.file.removesuffix('.gz')}", tmp); break
        except Exception as e:
            print("retry", r.file, e, flush=True); time.sleep(5 + 10 * attempt)
    with fits.open(tmp, memmap=False) as h:
        d = h[1].data
        D = pd.DataFrame({c.lower(): np.asarray(d[c]).astype(np.asarray(d[c]).dtype.newbyteorder("=")) for c in COLS})
    mj = np.array([float(v) for v in str(r.mjd_list).split()])
    D["tile"], D["purpose"], D["obs"] = r.tile, r.purpose, str(r.obs)
    D["mjd_mean"], D["mjd_first"], D["mjd_last"] = mj.mean(), r.mjd_first, r.mjd_last
    D["stack"] = os.path.basename(out)[:-8]
    D.to_parquet(out, index=False)
    os.remove(tmp)
    print(f"{i + 1}/{len(R)} {os.path.basename(out)} rows {len(D)} mjd {mj.mean():.2f} {r.purpose} {time.time() - t0:.0f}s", flush=True)

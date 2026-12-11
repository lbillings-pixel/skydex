"""Single-exposure point-source depth per filter, from the L4 catalogues (range reads, nothing saved but a summary).

For one exposure per visit (all 18 detectors): the PSF-flux error of faint, sky-limited point sources
(psf_flux_err, nJy) gives the 1-sigma point-source noise sigma_1. The formal error is then scaled by the
empirical factor measured with empty-sky capsules in the earlier Dataset K photometry (1.29-1.34; see the
published code README of roman-ecliptic-stare-asteroids, k_conf.py `noise_scale_r2`), as a range.
Also: PSF FWHM of bright unflagged point sources, the fraction of pixels inside catalogue segments
(a first estimate of area lost to masking), and source counts.

Usage: python -I depth.py <outdir> [exposure_number]
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from romankit import s3

VISITS = {"F146": "r0108301001001001001", "F106": "r0108301002001001001", "F158": "r0108301003001001001"}
COLS = ["ra", "dec", "psf_flux", "psf_flux_err", "psf_flags", "image_flags", "is_extended", "fwhm",
        "segment_area", "sharpness", "nn_distance", "kron_flux"]
NPIX = 4088 * 4088
EMP_SCALE = (1.29, 1.34)


def one(job):
    filt, visit, exp, det = job
    key = s3.l4_cat_key(visit, exp, det, filt)
    t = s3.read_parquet_columns(key, COLS).to_pandas()
    t["det"] = det
    t["filt"] = filt
    return t


def main():
    out = Path(sys.argv[1])
    exp = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    jobs = [(f, v, exp, d) for f, v in VISITS.items() for d in range(1, 19)]
    with ThreadPoolExecutor(12) as ex:
        T = pd.concat(list(ex.map(one, jobs)), ignore_index=True)
    T["mag"] = -2.5 * np.log10(T["psf_flux"].clip(lower=1e-3)) + 31.4
    res = {"exposure_number": exp}
    for f in VISITS:
        t = T[T.filt == f]
        good = (t.psf_flags == 0) & (t.psf_flux > 0) & np.isfinite(t.psf_flux_err)
        pt = good & (~t.is_extended.astype(bool))
        # sky-limited regime: faintest third of good point sources
        faint = pt & (t.mag > np.nanpercentile(t.mag[pt], 67))
        s1 = float(np.nanmedian(t.psf_flux_err[faint]))
        bright = pt & (t.mag.between(np.nanpercentile(t.mag[pt], 3), np.nanpercentile(t.mag[pt], 20)))
        seg_frac = float(t.segment_area.sum() / 0.11 ** 2 / (NPIX * 18))  # segment_area is in arcsec2 (parquet unit metadata)
        snr = t.psf_flux / t.psf_flux_err
        # completeness proxy: magnitude where the catalogue's point-source counts turn over
        h, edges = np.histogram(t.mag[pt], bins=np.arange(18, 30, 0.25))
        peak = float(edges[np.argmax(h)] + 0.125)
        res[f] = {"n_sources": int(len(t)), "n_good_point": int(pt.sum()), "sigma1_formal_nJy": s1,
                  "m5_formal_AB": float(-2.5 * np.log10(5 * s1) + 31.4),
                  "m5_empirical_AB": [float(-2.5 * np.log10(5 * s1 * k) + 31.4) for k in EMP_SCALE[::-1]],
                  "mag_at_snr5_median": float(np.nanmedian(t.mag[pt & snr.between(4.5, 5.5)])),
                  "fwhm_bright_median_arcsec": float(np.nanmedian(t.fwhm[bright])),
                  "segment_pixel_fraction": seg_frac, "count_peak_mag": peak,
                  "density_per_arcmin2": float(len(t) / (18 * NPIX * 0.11 ** 2 / 3600))}
    json.dump(res, open(out / "depth.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

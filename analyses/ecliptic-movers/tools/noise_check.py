"""Empirical point-source noise and PSF size per filter, from pixels (checks depth.py's catalogue-error method).

For one detector and two consecutive exposures per filter (L2 _cal.asdf, downloaded then deleted):
1. PSF: stack of normalised stamps of bright, unsaturated, isolated catalogue stars -> encircled energy
   EE(r), FWHM from the radial profile, and the noise-equivalent area NEA = 1 / sum(p^2) (p = PSF normalised
   to unit total within r = 12 px).
2. Difference image D = exposure 2 - exposure 1 (no dithers: same pixels; data + dumo, as the moving-object
   photometry uses): a PSF-weighted flux and an r = 2 px aperture sum at 4000 random empty positions
   (away from catalogue sources and bad pixels). Their robust scatter / sqrt(2) is the single-exposure noise,
   including correlated noise and imperfect cancellation of static sources.
3. Compare with sigma_pix x sqrt(NEA) and with the catalogue's psf_flux_err (depth.json).

Usage: python -I noise_check.py <tmpdir> <outputs/phaseB> [detector]
"""
import json
import sys
from pathlib import Path

import asdf
import numpy as np
import pandas as pd

from romankit import s3

VIS = {"F146": ("r0108301001001001001", 5, 6), "F106": ("r0108301002001001001", 5, 6), "F158": ("r0108301003001001001", 5, 6)}
RNG = np.random.default_rng(294)
BAD = (1 << 0) | (1 << 1) | (1 << 3) | (1 << 11) | (1 << 19) | (1 << 30)


def load(path):
    with asdf.open(path, lazy_load=False, memmap=False) as f:
        m = f.tree["roman"]
        data = np.asarray(m["data"], dtype=np.float64)
        dumo = np.asarray(m["dumo"], dtype=np.float64) if "dumo" in m else 0.0
        dq = np.asarray(m["dq"])
        ph = m["meta"]["photometry"]
        conv = float(ph["conversion_megajanskys"]) * float(ph["pixel_area"]) * 1e15  # MJy/sr * sr -> nJy
    return data, data + dumo, dq, conv


def main():
    tmp, out = Path(sys.argv[1]), Path(sys.argv[2])
    det = int(sys.argv[3]) if len(sys.argv) > 3 else 9
    tmp.mkdir(parents=True, exist_ok=True)
    depth = json.load(open(out / "depth.json"))
    res = {"detector": det}
    for filt, (visit, e1, e2) in VIS.items():
        paths = []
        for e in (e1, e2):
            key = s3.l2_key(visit, e, det, filt, "cal")
            p = tmp / key.rsplit("/", 1)[1]
            if not p.exists():
                s3.download(key, str(p))
            paths.append(p)
        d1, t1, q1, conv = load(paths[0])
        d2, t2, q2, _ = load(paths[1])
        cat = s3.read_parquet_columns(s3.l4_cat_key(visit, e1, det, filt),
                                      ["x_centroid", "y_centroid", "psf_flux", "psf_flags", "is_extended", "nn_distance", "segment_area"]).to_pandas()
        good = ((q1 & BAD) == 0) & ((q2 & BAD) == 0)
        # source mask: every catalogue source, radius from its segment area (+3 px)
        mask = np.zeros_like(good)
        yy, xx = np.mgrid[-15:16, -15:16]
        for x, y, a in zip(cat.x_centroid, cat.y_centroid, cat.segment_area):
            r = min(15, np.sqrt(max(a, 0.05) / 0.11 ** 2 / np.pi) + 3)
            xi, yi = int(round(x)), int(round(y))
            if 15 <= xi < 4088 - 15 and 15 <= yi < 4088 - 15:
                mask[yi - 15:yi + 16, xi - 15:xi + 16] |= (xx ** 2 + yy ** 2) <= r * r
        sky = good & ~mask
        med = np.median(d1[sky])
        sig_pix = 1.4826 * np.median(np.abs(d1[sky] - med))
        # PSF from bright isolated stars (exposure 1, data only)
        c = cat[(cat.psf_flags == 0) & (~cat.is_extended.astype(bool)) & (cat.nn_distance > 2.0)]
        c = c[(c.psf_flux > 0)].copy()
        c["m"] = -2.5 * np.log10(c.psf_flux) + 31.4
        c = c[(c.m > 18.5) & (c.m < 21.0)]
        stamps = []
        for x, y in zip(c.x_centroid, c.y_centroid):
            xi, yi = int(round(x)), int(round(y))
            if not (20 <= xi < 4068 and 20 <= yi < 4068):
                continue
            st = d1[yi - 12:yi + 13, xi - 12:xi + 13] - med
            g = good[yi - 12:yi + 13, xi - 12:xi + 13]
            if not g.all() or st.max() <= 0:
                continue
            stamps.append(st / st.sum())
        P = np.median(np.array(stamps), axis=0)
        P = P / P.sum()
        r = np.hypot(*np.mgrid[-12:13, -12:13])
        ee = {f"EE_r{k}": float(P[r <= k].sum()) for k in (1, 2, 3, 4, 6)}
        prof = [P[(r >= k - 0.5) & (r < k + 0.5)].mean() for k in range(0, 8)]
        half = prof[0] / 2
        k = next(i for i in range(1, 8) if prof[i] < half)
        fwhm_px = 2 * (k - 1 + (prof[k - 1] - half) / (prof[k - 1] - prof[k]))
        nea = 1.0 / np.sum(P ** 2)
        # empty positions in the difference image (data + dumo)
        D = t2 - t1
        Pw = P / np.sum(P ** 2)          # optimal weights: flux = sum(Pw * D) for a point source of unit total
        ap2 = r <= 2
        fl_psf, fl_ap = [], []
        tries = 0
        while len(fl_psf) < 4000 and tries < 200000:
            tries += 1
            x, y = RNG.integers(20, 4068, 2)
            sl = (slice(y - 12, y + 13), slice(x - 12, x + 13))
            if not sky[sl].all():
                continue
            s = D[sl]
            fl_psf.append(float(np.sum(Pw * s)))
            fl_ap.append(float(s[ap2].sum()))
        fl_psf, fl_ap = np.array(fl_psf), np.array(fl_ap)
        rob = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))  # noqa: E731
        s_psf_single = rob(fl_psf) / np.sqrt(2) * conv
        s_ap_single = rob(fl_ap) / np.sqrt(2) * conv / ee["EE_r2"]
        s_pred = sig_pix * np.sqrt(nea) * conv
        res[filt] = {"sigma_pix_nJy": sig_pix * conv, "fwhm_px_from_profile": fwhm_px, "fwhm_arcsec": fwhm_px * 0.11,
                     "NEA_px": float(nea), **ee, "n_stars": len(stamps), "n_empty": int(len(fl_psf)),
                     "sigma_point_pred_nJy": float(s_pred), "sigma_point_psfweighted_diff_nJy": float(s_psf_single),
                     "sigma_point_r2aperture_diff_nJy": float(s_ap_single),
                     "catalogue_psf_flux_err_nJy": depth[filt]["sigma1_formal_nJy"],
                     "ratio_measured_to_catalogue": float(s_psf_single / depth[filt]["sigma1_formal_nJy"]),
                     "m5_single_measured_AB": float(-2.5 * np.log10(5 * s_psf_single) + 31.4),
                     "frac_pix_masked_or_bad": float(1 - sky.mean())}
        print(filt, json.dumps(res[filt]), flush=True)
        for p in paths:
            p.unlink()
    json.dump(res, open(out / "noise_check.json", "w"), indent=1)


if __name__ == "__main__":
    main()

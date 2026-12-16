"""Amendment B2 TESS check: own aperture photometry from TESScut cutouts (docs/prereg.md B2).

Usage:
  python -I tess_check.py download <loop/tools dir> <cutout dir>
  python -I tess_check.py measure <cutout dir> <out tess_b2.json>
Cutouts: tess-s<sector>_<name>.fits (TESScut astrocut product, 15 x 15 px). Seeds fixed; no tuning after reading data.
"""
import json
import sys
import zipfile
from pathlib import Path

STARS = {  # name: (ra, dec, frequency d^-1, sectors)
    "BPS_CS_22959-0126": (284.70563, -64.76200, 129.1738, (66, 67, 93, 94, 101, 102, 103, 104)),
    "HD_69013": (123.6207046508789, -15.775416374206543, 125.195, (61, 88, 111)),
}
FMIN, FMAX, FSTEP = 50.0, 300.0, 0.002
TOL, HALF, EXCL, SNR_MIN = 0.05, 5.0, 0.1, 4.0
AVOID = (129.17, 125.20)


def download(tools, outdir):
    sys.path.insert(0, str(Path(tools).resolve()))
    import fetch
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for name, (ra, dec, _, sectors) in STARS.items():
        for s in sectors:
            dest = outdir / f"tess-s{s:04d}_{name}.fits"
            if dest.exists():
                continue
            url = (f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y=15&x=15"
                   f"&sector={s}&product=SPOC")
            z = outdir / f"_{name}_{s}.zip"
            fetch.download(url, z, timeout=900)
            head = z.read_bytes()[:4]
            if head != b"PK\x03\x04":
                z.unlink()
                print("not a zip (deleted):", name, s, head)
                continue
            with zipfile.ZipFile(z) as zf:
                fits_names = [n for n in zf.namelist() if n.endswith(".fits")]
                assert len(fits_names) == 1, fits_names
                dest.write_bytes(zf.read(fits_names[0]))
            z.unlink()
            print(name, s, dest.stat().st_size)


def amp_spectrum(t, y, freqs):
    from astropy.timeseries import LombScargle
    import numpy as np
    p = LombScargle(t, y, fit_mean=True, center_data=True, normalization="psd").power(freqs, method="fast")
    return np.sqrt(4.0 * p / len(t))  # amplitude (relative flux) for psd normalization


def snr_at(freqs, amp, f0):
    import numpy as np
    w = np.abs(freqs - f0) <= TOL
    k = np.where(w)[0][np.argmax(amp[w])]
    fpk = freqs[k]
    loc = (np.abs(freqs - fpk) <= HALF) & (np.abs(freqs - fpk) > EXCL)
    return float(fpk), float(amp[k]), float(amp[k] / np.median(amp[loc]))


def lightcurve(cube, t, q, mask_ap, bkg_mask):
    import numpy as np
    good = (q == 0) & np.isfinite(t) & np.all(np.isfinite(cube[:, mask_ap]), axis=1)
    bkg = np.nanmedian(cube[:, bkg_mask], axis=1)
    f = np.nansum(cube[:, mask_ap], axis=1) - bkg * mask_ap.sum()
    return good, f


def detrend(t, f):
    import numpy as np
    from scipy.ndimage import median_filter
    dt = np.median(np.diff(t))
    n = max(3, int(round(0.5 / dt)) | 1)
    trend = median_filter(f, size=n, mode="nearest")
    with np.errstate(divide="ignore", invalid="ignore"):
        y = f / trend - 1.0
    ok = np.isfinite(y) & (trend > 0)
    s = 1.4826 * np.median(np.abs(y[ok] - np.median(y[ok])))
    ok &= np.abs(y - np.median(y[ok])) <= 5 * s
    return ok, y


def measure(cdir, out):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    rng = np.random.default_rng(20261215)
    freqs = np.arange(FMIN, FMAX + FSTEP / 2, FSTEP)
    res = {"rules": "docs/prereg.md B2", "stars": {}}
    for name, (ra, dec, f0, sectors) in STARS.items():
        rows = []
        for s in sectors:
            p = Path(cdir) / f"tess-s{s:04d}_{name}.fits"
            if not p.exists():
                rows.append({"sector": s, "error": "no cutout"})
                continue
            with fits.open(p) as h:
                d = h[1].data
                t, cube, q = np.array(d["TIME"], float), np.array(d["FLUX"], float), np.array(d["QUALITY"])
                w = WCS(h[2].header)
                exptime = float(np.nanmedian(np.diff(t)) * 86400.0)
            x, y0 = w.all_world2pix([[ra, dec]], 0)[0]
            ix, iy = int(round(x)), int(round(y0))
            ny, nx = cube.shape[1:]
            ap = np.zeros((ny, nx), bool)
            ap[max(iy - 1, 0):iy + 2, max(ix - 1, 0):ix + 2] = True
            med = np.nanmedian(cube, axis=0)
            if not np.nanmedian(med) >= 1.0:  # B3: uncalibrated cutout (S102 has 0.2-0.6 e-/s in every pixel)
                rows.append({"sector": s, "error": "no usable flux (cutout median %.2f e-/s)" % float(np.nanmedian(med))})
                continue
            bkg_mask = med < np.nanpercentile(med, 30)
            good, f = lightcurve(cube, t, q, ap, bkg_mask)
            tt, ff = t[good], f[good]
            ok, yy = detrend(tt, ff)
            tt, yy = tt[ok], yy[ok]
            amp = amp_spectrum(tt, yy, freqs)
            fpk, apk, snr = snr_at(freqs, amp, f0)
            det = snr >= SNR_MIN
            nulls = []
            while len(nulls) < 10:
                fr = float(rng.uniform(FMIN + HALF, FMAX - HALF))
                if all(abs(fr - a) > 1.0 for a in AVOID):
                    nulls.append(snr_at(freqs, amp, fr)[2])
            row = {"sector": s, "cadence_s": round(exptime, 1), "n_points": int(len(tt)), "star_pixel": [ix, iy],
                   "f_peak": fpk, "amp_ppm": apk * 1e6, "snr": snr, "detected": bool(det),
                   "null_snr": nulls, "null_n_ge4": int(sum(v >= SNR_MIN for v in nulls))}
            if det:  # localisation: every pixel's own light curve at f_peak
                pam = np.full((ny, nx), np.nan)
                fgrid = np.array([fpk])
                for j in range(ny):
                    for i in range(nx):
                        pm = np.zeros((ny, nx), bool)
                        pm[j, i] = True
                        g2, f2 = lightcurve(cube, t, q, pm, bkg_mask)
                        if g2.sum() < 100:
                            continue
                        o2, y2 = detrend(t[g2], f2[g2])
                        if o2.sum() < 100:
                            continue
                        # amplitude in flux units (relative amp x pixel median flux), so faint pixels do not dominate
                        pam[j, i] = amp_spectrum(t[g2][o2], y2[o2], fgrid)[0] * np.nanmedian(f2[g2])
                jm, im = np.unravel_index(np.nanargmax(pam), pam.shape)
                row["max_pixel"] = [int(im), int(jm)]
                row["max_pixel_offset_px"] = float(np.hypot(im - ix, jm - iy))
                row["on_star"] = bool(max(abs(im - ix), abs(jm - iy)) <= 1)
            rows.append(row)
        nd = sum(1 for r in rows if r.get("detected"))
        res["stars"][name] = {"f0": f0, "sectors": rows, "n_sectors_measured": sum(1 for r in rows if "snr" in r),
                              "n_detected": nd,
                              "n_detected_on_star": sum(1 for r in rows if r.get("detected") and r.get("on_star"))}
    b, c = res["stars"]["BPS_CS_22959-0126"], res["stars"]["HD_69013"]
    pc = c["n_detected"] >= 1
    if pc and b["n_detected_on_star"] >= 4:
        v = "pulsation reproduced in our own photometry"
    elif pc and b["n_detected"] <= 1:
        v = "not reproduced"
    else:
        v = "uninformative"
    res["verdict"] = {"positive_control_detected": pc, "verdict": v}
    json.dump(res, open(out, "w", encoding="utf-8"), indent=1)
    print(json.dumps(res["verdict"]), "BPS detected", b["n_detected"], "on star", b["n_detected_on_star"],
          "of", b["n_sectors_measured"], "| HD 69013", c["n_detected"], "of", c["n_sectors_measured"])


if __name__ == "__main__":
    if sys.argv[1] == "download":
        download(sys.argv[2], sys.argv[3])
    else:
        measure(sys.argv[2], sys.argv[3])

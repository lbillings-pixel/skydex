"""Own photometry and localisation from TESScut pixels.
usage: pixels.py download <stars.json> <loop/tools> <cut_dir> | pixels.py measure <stars.json> <cut_dir> <out.json>
Star flux: 3x3 pixels around the catalogue position, minus the median of the faintest 40% of pixels, per cadence; then the cleaning of search.py.
p: exp(-highest normalised power within 0.05 /d of the searched frequency), for the number of sectors as Gamma(n).
Localisation: at the searched frequency every pixel's high-passed flux is fitted with a sine in phase with the star's own signal; a Gaussian (sigma free) is
fitted to that map. The offset of its centre from the catalogue position is given in pixels (1 pixel = 21 arcsec) with its scatter measured from 40 equal signals planted on the star at empty frequencies (A4)."""
import json, math, sys, zipfile
from pathlib import Path
STARS = {}  # tic: (ra, dec, [frequencies], [sectors]), filled from stars.json by load_stars()


def load_stars(p):
    STARS.update({int(k): tuple(v) for k, v in json.load(open(p)).items()})


def download(tools, out):
    sys.path.insert(0, tools)
    import fetch
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    for t, (ra, de, _, S) in STARS.items():
        for s in S:
            d = out / f"{t}_s{s:04d}.fits"
            if d.exists():
                continue
            z = out / f"{t}_{s}.zip"
            try:
                fetch.download(f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={de}&y=13&x=13&sector={s}&product=SPOC", z, timeout=600)
                with zipfile.ZipFile(z) as f:
                    n = [v for v in f.namelist() if v.endswith(".fits")]; d.write_bytes(f.read(n[0]))
                print(t, s, d.stat().st_size, len(n), flush=True)
            except Exception as e:
                print("FAIL", t, s, repr(e)[:150], flush=True)
            z.unlink(missing_ok=True)


def measure(cut, outp):
    import warnings
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import median_filter
    from scipy.optimize import least_squares
    from scipy.stats import gamma
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import search
    warnings.filterwarnings("ignore"); res = {}
    for t, (ra, de, fs, S) in STARS.items():
        rows = []; Z = []
        for s in S:
            p = Path(cut) / f"{t}_s{s:04d}.fits"
            if not p.exists():
                continue
            with fits.open(p) as h:
                d = h[1].data; tm = np.array(d["TIME"], float); C = np.array(d["FLUX"], float); q = np.array(d["QUALITY"]); w = WCS(h[2].header)
            x0, y0 = map(float, w.all_world2pix(ra, de, 0)); g = np.isfinite(tm) & (q == 0) & np.isfinite(C).all((1, 2)) & (C.sum((1, 2)) != 0); tm, C = tm[g], C[g]
            if len(tm) < 2000:
                rows.append(dict(sector=s, n=len(tm), note="too few points")); continue
            med = np.median(C, 0); b = med <= np.quantile(med, 0.4); C = C - np.median(C[:, b], 1)[:, None, None]
            i, j = round(y0), round(x0); f = C[:, i - 1:i + 2, j - 1:j + 2].sum((1, 2))
            if np.median(f) < 100:  # off the light-sensitive area: no starlight in the pixels (A2)
                rows.append(dict(sector=s, n=len(tm), note=f'no starlight: median flux {np.median(f):.1f} e/s')); continue
            ok = f > 0.5 * np.median(f); tm, C, f = tm[ok], C[ok], f[ok]
            c = search.clean(tm, f)
            tt, y, sd = c; z, a, m = search.norm_power(tt, y); Z.append(z); r = dict(sector=s, n=len(tt), ptp_ppm=round(sd * 1e6), freqs=[])
            H = C - median_filter(C, (217, 1, 1), mode="nearest"); e = abs(f / median_filter(f, 217) - 1) < 5 * sd; H, th = H[e], tm[e]
            for fr in fs:
                k = np.where(abs(search.F - fr) <= 0.05)[0]; k = k[np.argmax(z[k])]; F0 = search.F[k]
                fm = np.median(C, 0); N = np.maximum(H.std(0) * np.sqrt(2 / len(th)), 1e-9); Y, X = np.mgrid[:fm.shape[0], :fm.shape[1]]

                def locate(F_, extra=None):
                    B = np.c_[np.cos(2 * np.pi * F_ * th), np.sin(2 * np.pi * F_ * th)]; A = (np.linalg.pinv(B) @ H2).reshape(2, *fm.shape)
                    if extra is not None:
                        A = A + extra
                    v = A[:, i - 1:i + 2, j - 1:j + 2].sum((1, 2)); u = v / np.hypot(*v); M = u[0] * A[0] + u[1] * A[1]
                    return least_squares(lambda q: ((q[0] * np.exp(-((X - q[1]) ** 2 + (Y - q[2]) ** 2) / 2 / q[3] ** 2) - M) / N).ravel(), [max(M[i, j], N[i, j]), x0, y0, 0.9], bounds=([0, x0 - 5, y0 - 5, 0.5], [np.inf, x0 + 5, y0 + 5, 1.6])).x[1:3] - (x0, y0)

                H2 = H.reshape(len(th), -1); off = locate(F0); star_img = np.maximum(fm - np.median(fm), 0) * (np.hypot(X - x0, Y - y0) < 2.5)
                amp = math.sqrt(max(float(a[k]) ** 2 - float(m[k]) ** 2, float(m[k]) ** 2)); rng = np.random.default_rng(int(t) + s); sim = []
                for _ in range(40):  # the same signal planted on the star at empty frequencies: measured position scatter
                    while True:
                        Ft = rng.uniform(90, 205)
                        if all(abs(Ft - v) > 3 for v in fs):
                            break
                    ph = rng.uniform(0, 6.283); sim.append(locate(Ft, np.array([math.cos(ph), math.sin(ph)])[:, None, None] * amp * star_img))
                sim = np.array(sim); rad = np.hypot(*(off - np.median(sim, 0))); chance = float((1 + (np.hypot(*(sim - np.median(sim, 0)).T) >= rad).sum()) / 41)
                ff = least_squares(lambda q: (q[0] * np.exp(-((X - q[1]) ** 2 + (Y - q[2]) ** 2) / 2 / q[3] ** 2) - fm)[max(i - 2, 0):i + 3, max(j - 2, 0):j + 3].ravel(), [fm[i, j], x0, y0, 0.9], bounds=([0, x0 - 2, y0 - 2, 0.5], [np.inf, x0 + 2, y0 + 2, 1.6]))
                r["freqs"].append(dict(f=fr, f_peak=round(float(F0), 2), amp_ppm=round(float(a[k] * 1e6), 1), snr=round(float(a[k] / m[k] / 0.886), 1), p=float(math.exp(-z[k])), offset_px=[round(float(v), 2) for v in off], planted_median_px=[round(float(v), 2) for v in np.median(sim, 0)], planted_scatter_px=[round(float(v), 2) for v in 1.4826 * np.median(abs(sim - np.median(sim, 0)), 0)],
                                       chance_on_star=round(chance, 3), star_image_offset_px=[round(float(ff.x[1] - x0), 2), round(float(ff.x[2] - y0), 2)]))
            rows.append(r)
        comb = []
        if Z:
            T = np.sum(Z, 0)
            for fr in fs:
                w_ = abs(search.F - fr) <= 0.05; comb.append(dict(f=fr, p=float(gamma.sf(T[w_].max(), len(Z)))))
        res[t] = dict(sectors=rows, combined=comb); print(t, "combined", comb)
        for r in rows:
            print("  ", r)
    json.dump(res, open(outp, "w"), indent=0)


if __name__ == "__main__":
    load_stars(sys.argv[2])
    download(*sys.argv[3:5]) if sys.argv[1] == "download" else measure(*sys.argv[3:5])

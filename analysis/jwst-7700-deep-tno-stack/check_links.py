"""CPU float64 checks of accepted links, independent of the GPU stack and of the matched-filter maps.

usage: check_links.py <proc_dir> <cal_dir> <det> <tag> [max_links]
For each link with joint S/N >= 10 and dmag < 0.75:
- held-out test: orbit from two epochs (position + rate) predicts the third epoch's position;
- forced PSF photometry of every exposure at the orbit position (weighted fit of the PSF plus a constant);
- the same at 400 displaced paths (same motion, offsets 10-60 pixels), giving an empirical chance level and a local noise scale;
- distance of the track from static sources.
Writes <det><tag>_checks.json and, per link, <det><tag>_stamps_<i>.npy (3 epoch stacks on the moving frame, 3 on the sky, static image).
"""
import json
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from link import AS, GM, Orbit, use_headers  # noqa: E402

warnings.filterwarnings("ignore")
OS, HALF = 4, 10
TEXP = 901.9 / 86400                                     # exposure time, days; a moving source is trailed over it (amendment A8)
STEPS = (np.arange(9) - 4) / 9


def psf(epsf, dx, dy):
    c = HALF * OS
    return ndi.map_coordinates(epsf, [dy * OS + c, dx * OS + c], order=1)


def phot(d, v, x, y, epsf, r=4, trail=(0.0, 0.0)):
    """(flux * weight, weight) of a PSF at x, y in image d with pixel variance v; local constant removed. trail = motion (pixels) during the exposure."""
    x0, y0 = int(round(x)), int(round(y)); H, W = d.shape
    if not (r < x0 < W - r - 1 and r < y0 < H - r - 1):
        return 0.0, 0.0
    c = np.asarray(d[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1], float); yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    P = psf(epsf, xx - (x - x0), yy - (y - y0)) if trail == (0.0, 0.0) else np.mean([psf(epsf, xx - (x - x0) - s * trail[0], yy - (y - y0) - s * trail[1]) for s in STEPS], axis=0); ok = np.isfinite(c)
    if ok.sum() < 0.7 * ok.size or P[ok].sum() < 0.6 * P.sum():
        return 0.0, 0.0
    p, z = P[ok], c[ok]; pm = p - p.mean(); w = (pm ** 2).sum() / v
    return float((pm * z).sum() / v), float(w)


def main():
    proc, cald, det, tag = sys.argv[1:5]; nmax = int(sys.argv[5]) if len(sys.argv) > 5 else 20; use_headers(proc, tag)
    meta = json.load(open(f"{proc}/{det}{tag}_meta.json")); pad = meta["pad"]; mjd = np.array(meta["mjd"]); var = np.array(meta["var"]); zp = meta["zp"]
    w = WCS(fits.getheader(f"{cald}/{meta['files'][0]}", "SCI"), naxis=2)
    L = [r for r in json.load(open(f"{proc}/{det}{tag}_links.json")) if r["joint"] >= 10 and r["dmag"] < 0.75 and min(r["sn"]) >= 5][:nmax]
    T = json.load(open(f"{proc}/{det}{tag}_tracks.json")); Ji = np.linalg.inv(np.array(T["J"]))
    diff = np.load(f"{proc}/{det}{tag}_diff.npy", mmap_mode="r"); epsf = np.load(f"{proc}/{det}_epsf.npy").astype(float); static = np.load(f"{proc}/{det}_static.npy")
    out = []
    for n, r in enumerate(L):
        orb = Orbit(mjd, r["tm"], r["ra0"], r["de0"])
        e, q, nn = orb.e, orb.q, orb.n

        def track(a, b, g, o):
            dz, px, py = o.design(g); t = o.t
            X, Y = (a[0] + a[1] * t + px) / dz / AS, (b[0] + b[1] * t + py) / dz / AS
            u = nn[:, None] + e[:, None] * X + q[:, None] * Y; u /= np.linalg.norm(u, axis=0)
            ra, de = np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2])); x, y = w.all_world2pix(ra, de, 0)
            return x + pad, y + pad, X * AS, Y * AS
        x, y, _, _ = track(r["a"], r["b"], 1 / r["dist"], orb)
        # held-out: least squares over 1/d with two epochs of position and rate
        te = np.array(r["t"]); oe = Orbit(te, r["tm"], r["ra0"], r["de0"]); oe2 = Orbit(te + 0.02, r["tm"], r["ra0"], r["de0"])
        uu = [np.array([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]) for a, d in zip(r["ra"], r["dec"])]
        PX = np.array([[v @ e / (v @ nn) * AS, v @ q / (v @ nn) * AS] for v in uu])
        RV = np.array([Ji @ (T["epochs"][k]["tracks"][r["idx"][k]]["vx"], T["epochs"][k]["tracks"][r["idx"][k]]["vy"]) for k in range(3)]) * 24
        CV = [np.linalg.inv(Ji @ np.array(T["epochs"][k]["tracks"][r["idx"][k]]["cov"]).reshape(4, 4)[2:, 2:] @ Ji.T + np.eye(2) * 1e-4) / 576 for k in range(3)]
        held = []
        for h in range(3):
            use = [k for k in range(3) if k != h]; best = None
            for g in np.linspace(1 / 1000, 1 / 24, 400):
                dz, px, py = oe.design(g); dz2, px2, py2 = oe2.design(g); t = oe.t
                Z = PX * dz[:, None] - np.array([px, py]).T
                b = (Z[use[1]] - Z[use[0]]) / (t[use[1]] - t[use[0]]); a = Z[use[0]] - b * t[use[0]]
                if np.hypot(*b) > np.sqrt(2 * GM * g) * g * AS:
                    continue
                c2 = 0
                for k in use:
                    mv = (b + (np.array([px2[k], py2[k]]) - np.array([px[k], py[k]])) / 0.02 - PX[k] * (dz2[k] - dz[k]) / 0.02) / dz[k]
                    c2 += (RV[k] - mv) @ CV[k] @ (RV[k] - mv)
                if best is None or c2 < best[0]:
                    best = (c2, g, float(np.hypot(*((a + b * t[h] + np.array([px[h], py[h]])) / dz[h] - PX[h]))), 1 / g)
            held.append(dict(epoch=h + 1, miss_arcsec=best[2], dist=best[3]))
        tr = [np.concatenate([np.gradient(c[16 * j:16 * j + 16], mjd[16 * j:16 * j + 16]) for j in range(3)]) * TEXP for c in (x, y)]; tr = [(float(a), float(b)) for a, b in zip(*tr)]
        M = [phot(diff[k], var[k], x[k], y[k], epsf, trail=tr[k]) for k in range(48)]
        A, B = np.array(M).T; ep = np.repeat([0, 1, 2], 16)
        rng = np.random.default_rng(5); off = []
        while len(off) < 400:
            s, an = rng.uniform(10, 60), rng.uniform(0, 2 * np.pi); dx, dy = s * np.cos(an), s * np.sin(an)
            Q = np.array([phot(diff[k], var[k], x[k] + dx, y[k] + dy, epsf, trail=tr[k]) for k in range(0, 48)])
            if (Q[:, 1] > 0).sum() >= 24:
                off.append([Q[:, 0].sum() / np.sqrt(Q[:, 1].sum())] + [Q[ep == j, 0].sum() / np.sqrt(max(Q[ep == j, 1].sum(), 1e-9)) for j in range(3)])
        off = np.array(off); sc = 1.4826 * np.median(np.abs(off - np.median(off, axis=0)), axis=0)
        sn = np.array([A.sum() / np.sqrt(B.sum())] + [A[ep == j].sum() / np.sqrt(B[ep == j].sum()) for j in range(3)])
        fl = [A[ep == j].sum() / B[ep == j].sum() for j in range(3)]; fe = [float(sc[j + 1] / np.sqrt(B[ep == j].sum())) for j in range(3)]
        st = [float(np.nanmax(static[int(round(y[k])) - 4:int(round(y[k])) + 5, int(round(x[k])) - 4:int(round(x[k])) + 5]) / np.sqrt(var.mean())) for k in (7, 23, 39)]
        ks = np.arange(-15, 16); stamps = []
        for mode in ("move", "sky"):
            for j in range(3):
                im, we = np.zeros((31, 31)), np.zeros((31, 31)); kk = np.nonzero(ep == j)[0]
                for k in kk:
                    cx, cy = (x[k], y[k]) if mode == "move" else (x[kk].mean(), y[kk].mean())
                    yy, xx = np.meshgrid(cy + ks, cx + ks, indexing="ij"); y0, x0 = int(cy) - 20, int(cx) - 20
                    c = np.asarray(diff[k, y0:y0 + 42, x0:x0 + 42], float); ok = np.isfinite(c)
                    v = ndi.map_coordinates(np.where(ok, c, 0), [yy - y0, xx - x0], order=1); o = ndi.map_coordinates(ok.astype(float), [yy - y0, xx - x0], order=1)
                    im += np.where(o > 0.9, v, 0); we += o > 0.9
                stamps.append(im / np.maximum(we, 1))
        xs, ys = int(round(x.mean())), int(round(y.mean())); stamps.append(static[ys - 15:ys + 16, xs - 15:xs + 16])
        np.save(f"{proc}/{det}{tag}_stamps_{n}.npy", np.array(stamps))
        o = dict(i=n, joint_filter=r["joint"], dist=r["dist"], forced_joint=float(sn[0] / sc[0]), forced_sn=(sn[1:] / sc[1:]).tolist(), noise_scale=sc.tolist(), offpath_max=float((off[:, 0] / sc[0]).max()),
                 noff=len(off), mag=[float(zp - 2.5 * np.log10(f)) if f > 0 else None for f in fl], magerr=[float(1.0857 * a / b) if b > 0 else None for a, b in zip(fe, fl)],
                 held=held, static_peak_sigma=st, px=[[float(x[k]), float(y[k])] for k in (7, 23, 39)], ra=r["ra"], dec=r["dec"], t=r["t"],
                 exposure_sn=(A / np.sqrt(np.maximum(B, 1e-9)) / sc[0]).round(2).tolist())
        out.append(o)
        print(f"#{n} d {r['dist']:.1f} filter {r['joint']:.1f} forced {o['forced_joint']:.1f} epochs", np.round(o["forced_sn"], 1).tolist(), "off-path max", round(o["offpath_max"], 1), "mag", [m and round(m, 2) for m in o["mag"]],
              "+-", [m and round(m, 2) for m in o["magerr"]], "held-out miss", [round(h["miss_arcsec"], 3) for h in held], "static/sigma", np.round(st, 1).tolist())
    json.dump(out, open(f"{proc}/{det}{tag}_checks.json", "w"))


if __name__ == "__main__":
    main()

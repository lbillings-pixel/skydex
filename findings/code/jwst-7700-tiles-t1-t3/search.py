"""Steps 3-4 of the pre-registration: matched filter, straight-line stacking (GPU, search only), CPU float64 refit of each track.

usage: search.py <proc_dir> <cal_file_for_wcs> <det> <tag> [flip] [shuffle]     tag = "" or "_inj"
Writes <proc_dir>/<det><tag><null>_tracks.json : per epoch, tracks with refined x, y (reference grid, epoch mid-time),
vx, vy (pixels/h), flux, S/N, half S/Ns, largest single-exposure share, covariance.
"""
import json
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
from scipy.optimize import minimize
from scipy.signal import fftconvolve

warnings.filterwarnings("ignore")
OS, HALF = 4, 10
STEP = 0.0175                       # arcsec/h (pre-registered: at most 0.025)
RA, DE = (-1.00, 0.45), (-0.90, 0.90)
THR = 5.0


def pixel_psf(epsf):
    """PSF on whole pixels, averaged over sub-pixel phase."""
    c, k = HALF * OS, 5
    g = np.arange(-k, k + 1)
    P = np.zeros((2 * k + 1, 2 * k + 1))
    for a in np.arange(-0.375, 0.5, 0.25):
        for b in np.arange(-0.375, 0.5, 0.25):
            yy, xx = np.meshgrid(g + a, g + b, indexing="ij")
            P += ndi.map_coordinates(epsf, [yy * OS + c, xx * OS + c], order=1)
    return P / 16


def jac(cal, pad):
    w = WCS(fits.getheader(cal, "SCI"), naxis=2)
    c = 1023.5
    r0, d0 = w.all_pix2world(c, c, 0)
    e = 1e-4
    xr, yr = w.all_world2pix(r0 + e / np.cos(np.radians(d0)), d0, 0)
    xd, yd = w.all_world2pix(r0, d0 + e, 0)
    return np.array([[xr - c, xd - c], [yr - c, yd - c]]) / (e * 3600)        # pixels per arcsec on the sky (RA*cos, Dec)


def psi_phi(diff, var, P):
    psi, phi = [], []
    for d, v in zip(diff, var):
        ok = np.isfinite(d)
        psi.append(fftconvolve(np.where(ok, d, 0), P[::-1, ::-1], mode="same").astype("f4") / v)
        phi.append(np.maximum(fftconvolve(ok.astype("f4"), (P ** 2)[::-1, ::-1], mode="same"), 0).astype("f4") / v)
    return np.stack(psi), np.stack(phi)


def stack_search(psi, phi, dt, J, ra, de, c=3):
    """Best S/N per pixel over all rates. psi is summed exposure by exposure at each rate's own shifts, in half precision (relative error about 1e-3).
    The weight phi is smooth, so it is summed in two levels: four groups of four exposures at rates coarser by c, then the groups at each rate.
    Search only: every track is refitted in float64 in refine()."""
    import torch
    assert torch.cuda.is_available()
    n, H, W = psi.shape; full = float(np.median(phi.sum(0))); h = torch.float16; kw = dict(device="cuda", dtype=h); sc = full ** 0.5
    A, B = torch.from_numpy(psi / sc).cuda().to(h), torch.from_numpy(phi / full).cuda().to(h)     # then a / sqrt(b) is the S/N
    best = torch.zeros((H, W), **kw); arg = torch.zeros((H, W), dtype=torch.int16, device="cuda"); o = np.argsort(dt); G = [o[i:i + 4] for i in range(0, n, 4)]; tg = [dt[g].mean() for g in G]
    assert len(ra) * len(de) < 32767

    def add(dst, src, sx, sy):
        y0, y1, x0, x1 = max(0, -sy), min(H, H - sy), max(0, -sx), min(W, W - sx)
        dst[y0:y1, x0:x1] += src[y0 + sy:y1 + sy, x0 + sx:x1 + sx]
    for i0 in range(0, len(ra), c):
        for j0 in range(0, len(de), c):
            ia, jd = range(i0, min(i0 + c, len(ra))), range(j0, min(j0 + c, len(de))); v0 = J @ (ra[ia[0]:ia[-1] + 1].mean(), de[jd[0]:jd[-1] + 1].mean()); P = []
            for g, t in zip(G, tg):
                p = torch.zeros((H, W), **kw)
                for k in g:
                    add(p, B[k], int(round(v0[0] * (dt[k] - t))), int(round(v0[1] * (dt[k] - t))))
                P.append(p)
            for i in ia:
                for j in jd:
                    v = J @ (ra[i], de[j]); a, b = torch.zeros((H, W), **kw), torch.zeros((H, W), **kw)
                    for k in range(n):
                        add(a, A[k], int(round(v[0] * dt[k])), int(round(v[1] * dt[k])))
                    for p, t in zip(P, tg):
                        add(b, p, int(round(v[0] * t)), int(round(v[1] * t)))
                    a *= b.clamp_min(0.4).rsqrt_(); a *= b > 0.4; m = a > best
                    best = torch.where(m, a, best); arg.masked_fill_(m, i * len(de) + j)
    return best.float().cpu().numpy(), arg.cpu().numpy().astype(int)


def noise_norm(psi, phi, dt, J):
    """Robust scatter of fixed-rate stacks (per unit phi), median over eight rates of 0.25-0.6 arcsec/h."""
    out = []
    for k in range(8):
        sp, an = 0.25 + 0.05 * k, np.pi * (0.5 + k * 0.137)
        vx, vy = J @ (sp * np.cos(an), sp * np.sin(an))
        a = sum(np.roll(p, (-int(round(vy * t)), -int(round(vx * t))), (0, 1)) for p, t in zip(psi, dt))
        b = sum(np.roll(p, (-int(round(vy * t)), -int(round(vx * t))), (0, 1)) for p, t in zip(phi, dt))
        ok = b > 0.6 * np.median(b); z = a[ok] / np.sqrt(b[ok])
        out.append(1.4826 * np.median(np.abs(z - np.median(z))))
    return float(np.median(out))


def thin(yy, xx, s, rad=45):
    """Drop the trailing side-lobes of a brighter track: peaks within rad pixels that have under half its S/N."""
    o = np.argsort(-s); ky, kx, ks = [], [], []
    for i in o:
        if ks:
            a, b, c = np.array(ky), np.array(kx), np.array(ks)
            if (((a - yy[i]) ** 2 + (b - xx[i]) ** 2 < rad ** 2) & (c > 2 * s[i]) & (c > 15)).any():
                continue
        ky.append(yy[i]); kx.append(xx[i]); ks.append(s[i])
    return np.array(ky, int), np.array(kx, int)


def refine(a):
    """CPU float64 refit on cut-outs of psi and phi; returns None if the track leaves the cut-out or the data."""
    cps, cph, ox, oy, x, y, vx, vy, dt = a
    n = len(dt)
    # all cut-outs side by side (zero gaps between them), spline coefficients computed once
    ch, cw = cps.shape[1:]; g = 8
    ma, mb = np.zeros((ch + 2 * g, n * (cw + 2 * g))), np.zeros((ch + 2 * g, n * (cw + 2 * g)))
    for k in range(n):
        x0 = k * (cw + 2 * g) + g
        ma[g:g + ch, x0:x0 + cw], mb[g:g + ch, x0:x0 + cw] = cps[k], cph[k]
    ma = ndi.spline_filter(ma, order=3)
    off = np.arange(n) * (cw + 2 * g) + g

    def samp(p):
        X, Y = p[0] + p[2] * dt - ox, p[1] + p[3] * dt - oy
        ok = (X > -2) & (X < cw + 1) & (Y > -2) & (Y < ch + 1)
        c = [np.where(ok, Y, -g) + g, np.where(ok, X, -g / 2) + off]
        return ndi.map_coordinates(ma, c, order=3, prefilter=False) * ok, ndi.map_coordinates(mb, c, order=1) * ok

    def neg(q):
        A, B = samp((x + q[0], y + q[1], vx + q[2] / 2.0, vy + q[3] / 2.0))
        s = B.sum()
        return -A.sum() / np.sqrt(s) if s > 0 else 0.0
    r = minimize(neg, np.zeros(4), method="Nelder-Mead", options=dict(initial_simplex=np.vstack([np.zeros(4), 0.5 * np.eye(4)]), xatol=0.01, fatol=1e-3, maxiter=250))
    q = r.x
    if np.abs(q).max() > 4:
        return None
    p = (x + q[0], y + q[1], vx + q[2] / 2.0, vy + q[3] / 2.0)
    A, B = samp(p)
    if B.sum() <= 0:
        return None
    sn = A.sum() / np.sqrt(B.sum())
    u = np.nonzero(B > 0.5 * B.max())[0]                    # halves of the exposures that contain the source (near an edge only some do)
    h = [A[j].sum() / np.sqrt(max(B[j].sum(), 1e-12)) for j in (u[:len(u) // 2], u[len(u) // 2:])]
    # covariance from the curvature of S/N^2/2
    H = np.zeros((4, 4)); e = 0.25
    f0 = -0.5 * sn ** 2
    F = lambda z: -0.5 * neg(q + z) ** 2
    for i in range(4):
        for j in range(i, 4):
            a1, a2 = np.eye(4)[i] * e, np.eye(4)[j] * e
            H[i, j] = H[j, i] = (F(a1 + a2) - F(a1 - a2) - F(-a1 + a2) + F(-a1 - a2)) / (4 * e * e) if i != j else (F(a1) - 2 * f0 + F(-a1)) / e ** 2
    try:
        C = np.linalg.inv(H); assert (np.diag(C) > 0).all()
    except Exception:
        C = np.diag([0.3, 0.3, 0.1, 0.1]) ** 2 * 4
    S = np.diag([1, 1, 0.5, 0.5]); C = S @ C @ S
    return dict(x=p[0], y=p[1], vx=p[2], vy=p[3], flux=A.sum() / B.sum(), sn=sn, h1=h[0], h2=h[1], share=float(np.max(A) / A.sum()),
                nexp=int((B > 0.5 * np.max(B)).sum()), cov=C.ravel().tolist())


def main():
    proc, cal, det, tag = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    flags = sys.argv[5:]
    meta = json.load(open(proc / f"{det}{tag}_meta.json"))
    J = jac(cal, meta["pad"])
    P = pixel_psf(np.load(proc / f"{det}_epsf.npy"))
    diff = np.load(proc / f"{det}{tag}_diff.npy", mmap_mode="r")
    mjd, var = np.array(meta["mjd"]), np.array(meta["var"])
    ra, de = np.arange(RA[0], RA[1] + STEP / 2, STEP), np.arange(DE[0], DE[1] + STEP / 2, STEP)
    V = np.array([(J @ (a, d)) for a in ra for d in de])
    out = dict(det=det, tag=tag, flags=flags, J=J.tolist(), nrates=len(V), epochs=[])
    for ep in range(3):
        t = time.time(); s = slice(16 * ep, 16 * ep + 16)
        t0 = mjd[s].mean(); dt = (mjd[s] - t0) * 24
        if "shuffle" in flags:
            dt = dt[np.random.default_rng(100 + ep).permutation(16)]
        psi, phi = psi_phi(np.asarray(diff[s]) * (-1 if "flip" in flags else 1), var[s], P)
        best, arg = stack_search(psi, phi, dt, J, ra, de)
        # noise normalisation: the matched filter must have unit scatter at a fixed rate
        # (measured on moving stacks: at zero rate the template's own noise adds up and does not represent a moving track)
        norm = noise_norm(psi, phi, dt, J)
        pk = (best == ndi.maximum_filter(best, 13)) & (best > THR * norm * 0.96)
        yy, xx = np.nonzero(pk)
        npk = len(xx)
        yy, xx = thin(yy, xx, best[yy, xx])
        tg = time.time() - t
        jobs = []
        for x, y in zip(xx, yy):
            vx, vy = V[arg[y, x]]
            X, Y = x + vx * dt, y + vy * dt
            x0, x1 = int(max(0, X.min() - 8)), int(min(psi.shape[2], X.max() + 9)); y0, y1 = int(max(0, Y.min() - 8)), int(min(psi.shape[1], Y.max() + 9))
            jobs.append((psi[:, y0:y1, x0:x1], phi[:, y0:y1, x0:x1], x0, y0, float(x), float(y), vx, vy, dt))
        with ProcessPoolExecutor(8) as ex:
            R = list(ex.map(refine, jobs, chunksize=32))
        tr = []
        for r in R:
            if r is None:
                continue
            for k in ("sn", "h1", "h2"):
                r[k] /= norm
            r["cov"] = (np.array(r["cov"]) * norm ** 2).tolist()
            if r["sn"] >= THR and min(r["h1"], r["h2"]) >= 2.5 and r["share"] <= 0.40:
                tr.append(r)
        out["epochs"].append(dict(t0=float(t0), norm=float(norm), npeaks=int(npk), nkept=len(xx), tracks=tr))
        print(det + tag, flags, "epoch", ep + 1, "rates", len(V), "norm", round(float(norm), 3), "peaks", npk, "kept", len(xx), "tracks", len(tr),
              "S/N>7:", sum(r["sn"] > 7 for r in tr), "top", [round(float(r["sn"]), 1) for r in sorted(tr, key=lambda r: -r["sn"])[:6]],
              f"gpu {tg:.0f}s all {time.time()-t:.0f}s", flush=True)
    json.dump(out, open(proc / f"{det}{tag}{''.join('_' + f for f in flags)}_tracks.json", "w"))


if __name__ == "__main__":
    main()

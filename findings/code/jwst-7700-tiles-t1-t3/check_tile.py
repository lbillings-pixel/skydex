"""CPU float64 checks of the links that pass the linking cuts; independent of the matched-filter maps. Same code for real and injected links.

usage: check_tile.py <proc_dir> <cal_dir> <suffix: "" | _inj1 | _inj2> [n_displaced, default 400]
- held-out test: position and rate of two epochs predict the third epoch's position;
- forced photometry of every exposure, on whichever detector it lies, at the orbit position (PSF trailed over the exposure, local constant);
- the same on displaced copies of the path (offsets 0.3-1.8 arcsec), giving the noise scale and a chance level.
Writes checks<suffix>.json with, per link, accepted = all numerical acceptance rules of docs/prereg.md.
"""
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit import DET, FORCED, HELD, RATE_FLOOR, AS, Orbit, held_out, observer, passes, unit  # noqa: E402

warnings.filterwarnings("ignore")
OS, HALF, TEXP = 4, 10, 901.889 / 86400
STEPS = (np.arange(9) - 4) / 9
G = {}


def psf(epsf, dx, dy):
    return ndi.map_coordinates(epsf, [dy * OS + HALF * OS, dx * OS + HALF * OS], order=1)


def phot(d, v, x, y, epsf, r=4, trail=(0.0, 0.0)):
    """(flux * weight, weight) of a PSF at x, y in image d with pixel variance v; local constant removed; trail = motion (pixels) in the exposure."""
    H, W = d.shape
    if not (np.isfinite(x) and np.isfinite(y)):
        return 0.0, 0.0
    x0, y0 = int(round(x)), int(round(y))
    if not (r < x0 < W - r - 1 and r < y0 < H - r - 1):
        return 0.0, 0.0
    c = np.asarray(d[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1], float); yy, xx = np.mgrid[-r:r + 1, -r:r + 1]; ok = np.isfinite(c)
    P = psf(epsf, xx - (x - x0), yy - (y - y0)) if trail == (0.0, 0.0) else np.mean([psf(epsf, xx - (x - x0) - s * trail[0], yy - (y - y0) - s * trail[1]) for s in STEPS], axis=0)
    if ok.sum() < 0.7 * ok.size or P[ok].sum() < 0.6 * P.sum():
        return 0.0, 0.0
    p, z = P[ok], c[ok]; pm = p - p.mean(); w = (pm ** 2).sum() / v
    return float((pm * z).sum() / v), float(w)


def setup(proc, cal, tag):
    G["obs"] = observer(f"{proc}/jwst_ephem.json"); G["proc"] = proc
    for d in DET:
        m = json.load(open(f"{proc}/{d}_meta.json")); T = json.load(open(f"{proc}/{d}{tag}_tracks.json"))
        G[d] = dict(m=m, w=WCS(fits.getheader(f"{cal}/{m['files'][0]}", "SCI"), naxis=2), D=np.load(f"{proc}/{d}{tag}_diff.npy", mmap_mode="r"), e=np.load(f"{proc}/{d}_epsf.npy").astype(float),
                    s=np.load(f"{proc}/{d}_static.npy"), T=T, Ji=np.linalg.inv(np.array(T["J"])), var=np.array(json.load(open(f"{proc}/{d}{tag}_meta.json"))["var"]))


def path(d, ra, de):
    """Pixel path on the padded grid of detector d and its motion per exposure; None if the path stays clear of the grid."""
    g = G[d]; x, y = g["w"].wcs_world2pix(ra, de, 0); near = (x > -60) & (x < 2260) & (y > -60) & (y < 2110)
    if not near.any():
        return None
    q = g["w"].all_world2pix(ra, de, 0, quiet=True); x, y = np.where(near, q[0], np.nan) + g["m"]["pad"], np.where(near, q[1], np.nan) + g["m"]["pad"]; mj = np.array(g["m"]["mjd"])
    tr = [np.concatenate([np.gradient(c[16 * j:16 * j + 16], mj[16 * j:16 * j + 16]) for j in range(3)]) * TEXP for c in (x, y)]
    return x, y, np.nan_to_num(tr[0]), np.nan_to_num(tr[1])


def forced(ra, de, dets):
    """Weighted sums per exposure over the detectors; each exposure of the sky falls on one detector only."""
    A, B = np.zeros(48), np.zeros(48)
    for d in dets:
        p = path(d, ra, de)
        if p is None:
            continue
        g = G[d]
        for k in range(48):
            a, b = phot(g["D"][k], g["var"][k], p[0][k], p[1][k], g["e"], trail=(float(p[2][k]), float(p[3][k]))); s = 10 ** (0.4 * (G[DET[0]]["m"]["zp"] - g["m"]["zp"])); A[k] += a / s; B[k] += b / s ** 2
    return A, B


def epoch_scale(v, n, n0, joint):
    """Robust scatter of the displaced S/N values v of one epoch, over the displaced paths with at least half the exposures (n) of the real path (n0); the joint scale if under 20 qualify."""
    q = v[(n > 0) & (n >= 0.5 * n0)]
    return 1.4826 * np.median(np.abs(q - np.median(q))) if len(q) >= 20 else joint


def work(a):
    r, nd = a; mj = np.array(G["nrca1"]["m"]["mjd"]); o = Orbit(G["obs"], mj, r["tm"], r["ra0"], r["de0"]); ra, de = o.radec(r["a"], r["b"], 1 / r["dist"]); ep = np.repeat([0, 1, 2], 16)
    te = np.array(r["t"]); oe, oe2 = (Orbit(G["obs"], te + s, r["tm"], r["ra0"], r["de0"]) for s in (0, 0.02)); u = np.array([unit(i, j) for i, j in zip(r["ra"], r["dec"])])
    PX = np.stack([u @ oe.e / (u @ oe.n), u @ oe.q / (u @ oe.n)], 1) * AS; tr = [G[d]["T"]["epochs"][k]["tracks"][i] for k, (d, i) in enumerate(r["who"])]; J = [G[d]["Ji"] for d, _ in r["who"]]
    RV = np.array([j @ (q["vx"], q["vy"]) for j, q in zip(J, tr)]) * 24; CI = [np.linalg.inv(j @ np.array(q["cov"]).reshape(4, 4)[2:, 2:] @ j.T + np.eye(2) * RATE_FLOOR ** 2) / 576 for j, q in zip(J, tr)]
    held = held_out(PX, RV, CI, oe, oe2); dets = [d for d in DET if path(d, ra, de) is not None]; A, B = forced(ra, de, dets); sums = lambda A, B: [A.sum() / np.sqrt(max(B.sum(), 1e-9))] + [A[ep == j].sum() / np.sqrt(max(B[ep == j].sum(), 1e-9)) for j in range(3)]
    rng = np.random.default_rng(5); off, cnt = [], []; tries = 0; ne = lambda B: [int((B[ep == j] > 0).sum()) for j in range(3)]
    while len(off) < nd and tries < 5 * nd:
        tries += 1; s, an = rng.uniform(0.3, 1.8) / 3600, rng.uniform(0, 2 * np.pi); a2, b2 = forced(ra + s * np.cos(an) / np.cos(np.radians(r["de0"])), de + s * np.sin(an), dets)
        if (b2 > 0).sum() >= 24:
            off.append(sums(a2, b2)); cnt.append(ne(b2))
    if len(off) < 10:
        return dict(joint=r["joint"], accepted=False, reason="too few displaced paths")
    off = np.array(off); cnt = np.array(cnt); s0 = 1.4826 * np.median(np.abs(off[:, 0] - np.median(off[:, 0]))); sc = np.array([s0] + [epoch_scale(off[:, j + 1], cnt[:, j], ne(B)[j], s0) for j in range(3)]); sn = np.array(sums(A, B)) / sc; fl = [A[ep == j].sum() / max(B[ep == j].sum(), 1e-9) for j in range(3)]; zp = G[DET[0]]["m"]["zp"]
    st = []
    for k in (7, 23, 39):
        d = r["who"][k // 16][0]; p = path(d, ra, de); x, y = p[0][k], p[1][k]; c = G[d]["s"][max(int(y) - 4, 0):int(y) + 6, max(int(x) - 4, 0):int(x) + 6] if np.isfinite(x) and np.isfinite(y) else np.zeros((0, 0)); st.append(float(np.nanmax(c) / np.sqrt(G[d]["var"].mean())) if c.size and np.isfinite(c).any() else None)
    omax = float((off[:, 0] / sc[0]).max())
    return dict(joint=r["joint"], sn=r["sn"], rms=r["rms"], chi2rate=r["chi2rate"], who=r["who"], dist=r["dist"], t=r["t"], ra=r["ra"], dec=r["dec"], a=r["a"], b=r["b"], tm=r["tm"], ra0=r["ra0"], de0=r["de0"], held=held,
                forced_joint=float(sn[0]), forced_sn=sn[1:].tolist(), noise_scale=sc.tolist(), offpath_max=omax, noff=len(off), exposures=[int((B[ep == j] > 0).sum()) for j in range(3)], largest_share=float(np.max(A) / A.sum()) if A.sum() > 0 else None,
                mag_psf=[float(zp - 2.5 * np.log10(f)) if f > 0 else None for f in fl], magerr=[float(1.0857 * sc[j + 1] / np.sqrt(max(B[ep == j].sum(), 1e-9)) / fl[j]) if fl[j] > 0 else None for j in range(3)],
                static_sigma=st, accepted=bool(max(held) < HELD and sn[0] >= FORCED and sn[0] > omax), detectors=dets)


def main():
    proc, cal, tag = sys.argv[1:4]; nd = int(sys.argv[4]) if len(sys.argv) > 4 else 400; L = [r for r in json.load(open(f"{proc}/links{tag}.json")) if passes(r)]
    with ProcessPoolExecutor(6, initializer=setup, initargs=(proc, cal, tag)) as ex:
        R = list(ex.map(work, [(r, nd) for r in L]))
    json.dump(R, open(f"{proc}/checks{tag}.json", "w")); print("tile" + tag, "links", len(R), "accepted", sum(r["accepted"] for r in R), flush=True)
    for r in R if not tag else []:
        if "held" in r:
            print("  ok" if r["accepted"] else "  NO", [w[0] for w in r["who"]], f"d {r['dist']:.1f} filter {r['joint']:.1f} forced {r['forced_joint']:.1f}", np.round(r["forced_sn"], 1).tolist(), "off max", round(r["offpath_max"], 1), "mag(psf)", [m and round(m, 2) for m in r["mag_psf"]],
                  "held", np.round(r["held"], 3).tolist(), "nexp", r["exposures"], "static", [s and round(s, 1) for s in r["static_sigma"]])


if __name__ == "__main__":
    main()

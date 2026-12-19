"""Simulated TNOs over the whole tile (all eight detectors, gaps and edges included), independent of the linker's approximations:
the observer position is each exposure's own header value (moved by the header velocity to the mid-time), the light travel time is included,
and the path is a full two-body orbit with radial motion.

usage: inject_tile.py <cal_dir> <proc_dir> <n> <seed> <out.json>
"""
import json
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit import DET, GM, unit  # noqa: E402

warnings.filterwarnings("ignore")
POLE = np.array([0, -0.3977771559, 0.9174820621]); C_AU = 173.1446


def kepler(r0, v0, dt):
    """Two-body path by RK4 steps of at most 0.25 d (far below 1 m error here)."""
    n = max(1, int(abs(dt) / 0.25) + 1); h = dt / n; r, v = r0.copy(), v0.copy(); f = lambda x: -GM * x / np.linalg.norm(x) ** 3
    for _ in range(n):
        a1 = f(r); a2 = f(r + h / 2 * v); a3 = f(r + h / 2 * v + h * h / 4 * a1); a4 = f(r + h * v + h * h / 2 * a2)
        r, v = r + h * v + h * h / 6 * (a1 + a2 + a3), v + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
    return r


def main():
    cal, proc, n, seed, outf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    E = json.load(open(f"{proc}/jwst_ephem.json")); mid = np.array(E["expmid"]); V = np.array(E["vel_au_day"]); O = np.array(E["xyz_au"]) + V * (mid - np.array(E["mjd"]))[:, None]
    M = {d: json.load(open(f"{proc}/{d}_meta.json")) for d in DET}; W = {d: WCS(fits.getheader(f"{cal}/{m['files'][0]}", "SCI"), naxis=2) for d, m in M.items()}
    W1 = {d: [WCS(fits.getheader(f"{cal}/{f}", "SCI"), naxis=2) for f in m["files"]] for d, m in M.items()}
    rng = np.random.default_rng(seed); k0 = 24; tm = mid[k0]; out, tries = [], 0

    def sky(r, v, k, dt=0.0):
        t = mid[k] + dt; o = O[k] + V[k] * dt; x = kepler(r, v, t - tm)
        for _ in range(2):
            d = np.linalg.norm(x - o); x = kepler(r, v, t - d / C_AU - tm)
        u = x - o; return np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2] / np.linalg.norm(u))), np.linalg.norm(u)
    while len(out) < n:
        tries += 1; det = DET[rng.integers(8)]
        ra, dec = W[det].all_pix2world(rng.uniform(0, 2047 + 145), rng.uniform(0, 2047), 0); d = np.exp(rng.uniform(np.log(29), np.log(100))); r = O[k0] + d * unit(ra, dec); R = np.linalg.norm(r)
        q = rng.normal(size=3); q /= np.linalg.norm(q); v = q * np.sqrt(GM / R * rng.uniform(0.6, 1.4)); h = np.cross(r, v)
        if np.degrees(np.arccos(h @ POLE / np.linalg.norm(h))) > 40 or abs(v @ r / R) > 0.4 * np.linalg.norm(v) or R < 30:
            continue
        r = kepler(r, v, d / C_AU)                          # the state at tm of a body seen at (ra, dec) by light that left it d/c earlier
        P = np.array([sky(r, v, k) for k in range(48)]); Q = np.array([sky(r, v, k, 0.005) for k in range(48)]); c = np.cos(np.radians(P[:, 1]))
        on = np.zeros(48, int)                              # exposures in which it lies on a detector
        for e in DET:
            for k in range(48):
                x, y = W1[e][k].wcs_world2pix(P[k, 0], P[k, 1], 0); on[k] |= bool(-60 < x < 2107 and -60 < y < 2107) and bool((lambda a: 4 < a[0] < 2043 and 4 < a[1] < 2043)(W1[e][k].all_world2pix(P[k, 0], P[k, 1], 0, quiet=True)))
        out.append(dict(id=len(out), dist=float(P[24, 2]), det=det, mag=float(rng.uniform(26.5, 30.7)), mjd=mid.tolist(), ra=P[:, 0].tolist(), dec=P[:, 1].tolist(),
                        vra=((Q[:, 0] - P[:, 0]) * c * 3600 / 0.12).tolist(), vdec=((Q[:, 1] - P[:, 1]) * 3600 / 0.12).tolist(), nexp=[int(on[16 * e:16 * e + 16].sum()) for e in range(3)]))
    json.dump(out, open(outf, "w")); nx = np.array([o["nexp"] for o in out]); print("injected", n, "of", tries, "draws; on a detector in >= 8 exposures of all epochs:", round(float((nx >= 8).all(1).mean()), 3))


if __name__ == "__main__":
    main()

"""Synthetic TNOs for one detector: bound heliocentric two-body orbits at 30-100 au crossing the detector, mag 26-31.

usage: make_inject.py <proc_dir> <cal_file_for_wcs> <det> <n> <seed> <out.json>
Observer = Earth scaled to 1.01 au from the Sun (the L2 approximation; the parallax error this makes is common to the injections and
the linker and far below the cuts).
"""
import json
import sys
import warnings

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

warnings.filterwarnings("ignore")
GM = 2.9591220828559e-4
POLE = np.array([0, -0.3977771559, 0.9174820621])


def observer(m):
    t = Time(m, format="mjd", scale="utc").tdb
    s = get_body_barycentric("sun", t).xyz.to_value("au")
    return s + 1.01 * (get_body_barycentric("earth", t).xyz.to_value("au") - s)


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])


def radec(x):
    return np.degrees(np.arctan2(x[1], x[0])) % 360, np.degrees(np.arcsin(x[2] / np.linalg.norm(x, axis=0)))


def main():
    proc, cal, det, n, seed, outf = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    mjd = np.array(json.load(open(f"{proc}/{det}_meta.json"))["mjd"])
    w = WCS(fits.getheader(cal, "SCI"), naxis=2)
    rng = np.random.default_rng(seed)
    tm = mjd.mean(); E = np.array([observer(m) for m in mjd]).T; Em = observer(tm)
    E2 = np.array([observer(m + 0.02) for m in mjd]).T
    out, tries = [], 0
    while len(out) < n:
        tries += 1
        ra, dec = w.all_pix2world(rng.uniform(60, 1988), rng.uniform(60, 1988), 0)
        d = np.exp(rng.uniform(np.log(29), np.log(100)))
        r = Em + d * unit(ra, dec); R = np.linalg.norm(r)
        q = rng.normal(size=3); q /= np.linalg.norm(q)
        v = q * np.sqrt(GM / R * rng.uniform(0.6, 1.4))
        h = np.cross(r, v); inc = np.degrees(np.arccos(h @ POLE / np.linalg.norm(h)))
        # observable at a typical part of the orbit: radial speed below 40% of the total, inclination below 40 deg
        if inc > 40 or abs(v @ r / R) > 0.4 * np.linalg.norm(v) or R < 30:
            continue
        acc = -GM * r / R ** 3
        pos = lambda dt, obs: r[:, None] + v[:, None] * dt + 0.5 * acc[:, None] * dt ** 2 - obs
        a, b = radec(pos(mjd - tm, E)); a2, b2 = radec(pos(mjd + 0.02 - tm, E2))
        x, y = w.all_world2pix(a, b, 0)
        if not ((x > 15) & (x < 2032) & (y > 15) & (y < 2032)).all():
            continue                                        # on this detector at all three epochs
        out.append(dict(id=len(out), dist=float(np.linalg.norm(r - Em)), inc=float(inc), mag=float(rng.uniform(26, 31)), mjd=mjd.tolist(),
                        ra=a.tolist(), dec=b.tolist(), vra=((a2 - a) * np.cos(np.radians(b)) * 3600 / 0.48).tolist(), vdec=((b2 - b) * 3600 / 0.48).tolist()))
    json.dump(out, open(outf, "w"))
    vr = np.array([[o["vra"][0], o["vdec"][0]] for o in out])
    print(det, "injected", len(out), "of", tries, "draws; RA rate", vr[:, 0].min().round(3), vr[:, 0].max().round(3), "Dec rate", vr[:, 1].min().round(3), vr[:, 1].max().round(3))


if __name__ == "__main__":
    main()

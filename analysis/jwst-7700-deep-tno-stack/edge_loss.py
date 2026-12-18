"""Share of simulated TNOs (the injection orbit prior) on a detector at the mean time that stay on it, as the injections were required to. usage: edge_loss.py <proc_dir> <cal_dir> <out.json>"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parent))
import jwst_ephem  # noqa: E402
from make_inject import GM, POLE, radec, unit  # noqa: E402

warnings.filterwarnings("ignore"); proc, cal, out = sys.argv[1:4]; obs = jwst_ephem.observer(f"{proc}/jwst_ephem.json")[0]; m = json.load(open(f"{proc}/nrca2_meta.json")); mj = np.array(m["mjd"]); W = [WCS(fits.getheader(f"{cal}/{f}", "SCI"), naxis=2) for f in m["files"]]
tm = mj.mean(); E = np.array([obs(x) for x in mj]).T; Em = obs(tm); rng = np.random.default_rng(21); n = stay = seven = 0; dt = mj - tm
while n < 2000:
    r = Em + np.exp(rng.uniform(np.log(29), np.log(100))) * unit(*W[24].all_pix2world(rng.uniform(0, 2047), rng.uniform(0, 2047), 0)); R = np.linalg.norm(r); q = rng.normal(size=3); v = q / np.linalg.norm(q) * np.sqrt(GM / R * rng.uniform(0.6, 1.4)); h = np.cross(r, v)
    if np.degrees(np.arccos(h @ POLE / np.linalg.norm(h))) > 40 or abs(v @ r / R) > 0.4 * np.linalg.norm(v) or R < 30:
        continue
    a, b = radec(r[:, None] + v[:, None] * dt - 0.5 * GM * r[:, None] / R ** 3 * dt ** 2 - E); x, y = W[0].all_world2pix(a, b, 0); n += 1; stay += bool(((x > 15) & (x < 2032) & (y > 15) & (y < 2032)).all())
    p = np.array([W[k].all_world2pix(a[k], b[k], 0) for k in range(0, 48)]); on = ((p > 0) & (p < 2047)).all(1); seven += all(on[16 * e:16 * e + 16].sum() >= 7 for e in range(3))
R = dict(n=n, stay=stay / n, seven_per_epoch=seven / n); json.dump(R, open(out, "w")); print(R)

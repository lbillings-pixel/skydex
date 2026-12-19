"""JWST barycentric position (au, ICRS) from the definitive ephemeris keywords of the calibrated exposures (amendment A7).

usage: jwst_ephem.py <cal_dir> <proc_dir>   writes <proc_dir>/jwst_ephem.json
observer(json) returns a function of MJD (UTC): the 1.01 x Earth-Sun model plus a quadratic fit in time of (header - model).
"""
import json
import sys
import warnings

import numpy as np
from astropy.io import fits

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_inject import observer as model  # noqa: E402

AU = 149597870.7


def observer(path):
    E = json.load(open(path)); t, X = np.array(E["mjd"]), np.array(E["xyz_au"]); t0 = t.mean(); R = X - np.array([model(m) for m in t])
    C = np.polyfit(t - t0, R, 2); fit = np.stack([np.polyval(C[:, i], t - t0) for i in range(3)], 1)
    return (lambda m: model(m) + np.array([np.polyval(C[:, i], m - t0) for i in range(3)])), float(np.abs(R - fit).max() * AU), float(np.linalg.norm(R, axis=1).mean() * AU)


if __name__ == "__main__":
    warnings.filterwarnings("ignore"); cal, proc = sys.argv[1:3]; m = json.load(open(f"{proc}/nrca2_meta.json")); t, X = [], []
    for f in m["files"]:
        h = fits.getheader(f"{cal}/{f}", "SCI"); assert h["EPH_TYPE"] == "Definitive" and h["REFFRAME"] == "EME2000"
        t.append(h["EPH_TIME"]); X.append([h[k] / AU for k in ("JWST_X", "JWST_Y", "JWST_Z")])
    json.dump(dict(mjd=t, xyz_au=X), open(f"{proc}/jwst_ephem.json", "w")); _, r, o = observer(f"{proc}/jwst_ephem.json"); print("EPH_TIME minus exposure mid-time, min:", round(float(np.ptp(np.array(t) - np.array(m["mjd"])) * 1440), 2), "spread,", round(float(np.mean(np.array(t) - np.array(m["mjd"])) * 1440), 2), "mean | fit residual km", round(r, 1), "| mean offset of the old model km", round(o))

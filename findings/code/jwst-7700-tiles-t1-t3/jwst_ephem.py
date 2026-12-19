"""JWST position and velocity (ICRS, barycentric) from the header of every exposure. usage: jwst_ephem.py <cal_dir> <proc_dir>"""
import glob
import json
import sys
import warnings

import numpy as np
from astropy.io import fits

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit import AU, observer  # noqa: E402

if __name__ == "__main__":
    warnings.filterwarnings("ignore"); cal, proc = sys.argv[1:3]; t, X, V, M = [], [], [], []
    for f in sorted(glob.glob(f"{cal}/*_nrca1_cal.fits")):
        with fits.open(f) as q:
            h, p = q["SCI"].header, q[0].header
        assert h["EPH_TYPE"] == "Definitive" and h["REFFRAME"] == "EME2000"
        t.append(h["EPH_TIME"]); X.append([h[k] / AU for k in ("JWST_X", "JWST_Y", "JWST_Z")]); V.append([h[k] * 86400 / AU for k in ("JWST_DX", "JWST_DY", "JWST_DZ")]); M.append(float(h.get("EXPMID") or p.get("EXPMID")))
    assert len(t) == 48
    json.dump(dict(mjd=t, xyz_au=X, vel_au_day=V, expmid=M), open(f"{proc}/jwst_ephem.json", "w")); o = observer(f"{proc}/jwst_ephem.json")
    print("fit minus header, km, max", round(float(max(np.linalg.norm(o(a) - b) for a, b in zip(t, X)) * AU), 1), "| EPH_TIME minus EXPMID, min", round(float(np.mean(np.array(t) - M) * 1440), 2))

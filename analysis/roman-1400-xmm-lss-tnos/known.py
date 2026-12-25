"""Catalogued bodies in the field as seen from Roman (JPL small-body identification, second pass with numerical integration),
at six times across the passes. Two sets: everything with perihelion beyond 5 au, and all bodies (for asteroids).
usage: known.py <loop/tools> <roman_xyz.csv> <out dir>"""
import json
import sys
import urllib.parse
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
o = np.loadtxt(sys.argv[2], delimiter=",", skiprows=1); S = CubicSpline(o[:, 0], o[:, 1:4]); V = S.derivative()
for name, cons, times in (("distant", {"AND": ["q|GT|5"]}, np.arange(61397.0, 61400.0, 0.5)), ("all", None, [61398.2])):
    for mjd in times:
        jd = mjd + 2400000.5; f = out / f"known_{name}_{mjd:.2f}.json"
        q = {"xobs-hel": ",".join("%.10f" % v for v in (*S(jd + 69.184 / 86400), *V(jd + 69.184 / 86400))), "obs-time": "%.5f" % jd,
             "fov-ra-center": "02-22-36", "fov-dec-center": "M04-51-00", "fov-ra-hwidth": 2.1, "fov-dec-hwidth": 2.1,
             "two-pass": "true", "suppress-first-pass": "true", "mag-required": "false"}
        if cons:
            q["sb-cdata"] = json.dumps(cons)
        if not f.exists():
            f.write_bytes(fetch.get("https://ssd-api.jpl.nasa.gov/sb_ident.api?" + urllib.parse.urlencode(q), timeout=600))
        r = json.loads(f.read_text()); rows = r.get("data_second_pass") or []
        print(name, mjd, "first", r.get("n_first_pass"), "second", r.get("n_second_pass"), r.get("observer"), r.get("error", ""), flush=True)
        if name == "distant" and mjd == times[0]:
            print(r.get("fields_second")); [print("  ", x) for x in rows]

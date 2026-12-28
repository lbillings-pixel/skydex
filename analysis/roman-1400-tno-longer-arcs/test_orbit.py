"""Check orbit.py against JPL Horizons for 2015 TP362 (not a control): state at T0 -> topocentric places at Cerro Tololo (W84 site 807) 2023-2026, and from Roman; then a fit to 4 days of Roman places.
usage: test_orbit.py <loop/tools> <ref dir>"""
import sys, urllib.parse, re
from pathlib import Path
import numpy as np
sys.path[:0] = [sys.argv[1], str(Path(__file__).parent)]; import fetch; import orbit as o
ref = Path(sys.argv[2]); R = o.Ref(ref); N = "2015 TP362"
def hz(tag, **k):
    f = ref / f"test_{tag}.txt"
    if not f.exists():
        q = dict(format="text", COMMAND=f"'DES={N};'", OBJ_DATA="NO", MAKE_EPHEM="YES", CSV_FORMAT="YES"); q.update(k); f.write_bytes(fetch.get("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)))
    s = f.read_text(); assert "$$SOE" in s, s[-800:]; return [[c.strip() for c in l.split(",")] for l in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
v = hz("vec", EPHEM_TYPE="VECTORS", CENTER="'500@0'", TLIST="'2461400.5'", REF_PLANE="FRAME", REF_SYSTEM="ICRF", OUT_UNITS="AU-D", VEC_TABLE="2", TIME_TYPE="TDB")[0]
x, w = np.array(v[2:5], float), np.array(v[5:8], float)
def ephem(tag, c, a, b, st): 
    r = hz(tag, EPHEM_TYPE="OBSERVER", CENTER=f"'{c}'", START_TIME=f"'{a}'", STOP_TIME=f"'{b}'", STEP_SIZE=f"'{st}'", QUANTITIES="'1'", ANG_FORMAT="DEG", EXTRA_PREC="YES", CAL_FORMAT="JD"); return np.array([[float(z[0]) - 2400000.5, float(z[3]), float(z[4])] for z in r])
E = ephem("ctio", "807", "2023-07-01", "2026-12-20", "23d"); B = o.basis(*E[-1, 1:]); p = o.params(x, w, B)[0]
d = o.path(p, B, E[:, 0], R.ctio(E[:, 0]), R)[0] - o.tan(E[:, 1], E[:, 2], B); print("CTIO 2023-26: max difference %.4f arcsec over %d dates" % (np.hypot(*d.T).max(), len(d)))
Q = ephem("roman", "500@-211", "2026-12-23 06:00", "2026-12-27 18:00", "9h"); d = o.path(p, B, Q[:, 0], R.roman(Q[:, 0]), R)[0] - o.tan(Q[:, 1], Q[:, 2], B); print("Roman: max difference %.4f arcsec" % np.hypot(*d.T).max())
rng = np.random.default_rng(1); pl = []
for k in range(30):
    s = np.full(len(Q), .015); z = o.tan(Q[:, 1], Q[:, 2], B) + rng.normal(0, .015, (len(Q), 2)); f, Cv, c2, _ = o.fit(Q[:, 0], z, s, R.roman(Q[:, 0]), B, R); u = f - p; pl.append([u @ np.linalg.solve(Cv, u), c2])
pl = np.array(pl); print("fit: true orbit's Mahalanobis^2 median %.1f, max %.1f (6 dof: median 5.3); chi2 median %.1f for %d data" % (np.median(pl[:, 0]), pl[:, 0].max(), np.median(pl[:, 1]), 2 * len(Q)))
print("elements a e i q", [round(float(z[0]), 4) for z in o.elements(p, B)])

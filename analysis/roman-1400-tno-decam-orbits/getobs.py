"""Barycentric positions (ICRF, au, TDB) from JPL Horizons: Roman (hourly), Cerro Tololo (hourly through each season), Sun and giant planets (10 days).
usage: getobs.py <loop/tools> <out dir>"""
import sys, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
def vec(name, cmd, a, b, step, center="500@0"):
    f = out / f"{name}.txt"
    if not f.exists():
        q = dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="VECTORS", CENTER=f"'{center}'", START_TIME=f"'{a}'", STOP_TIME=f"'{b}'",
                 STEP_SIZE=f"'{step}'", REF_PLANE="FRAME", REF_SYSTEM="ICRF", OUT_UNITS="AU-D", VEC_TABLE="2", CSV_FORMAT="YES", TIME_TYPE="TDB")
        f.write_bytes(fetch.get("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)))
    s = f.read_text()
    if "$$SOE" not in s: print(s[-1500:]); raise SystemExit(name)
    r = [l.split(",") for l in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]; sg = -1 if center != "500@0" else 1
    (out / f"{name}.csv").write_text("jd_tdb,x,y,z,vx,vy,vz\n" + "".join(",".join([x[0].strip()] + [repr(sg * float(v)) for v in x[2:8]]) + "\n" for x in r))
    print(name, len(r), [l.strip() for l in s.splitlines() if l.startswith(("Target body", "Center body", "Center-site"))])
vec("roman", "-211", "2026-12-22 12:00", "2026-12-28 12:00", "1h")
for n, c in (("sun", 10), ("jupiter", 5), ("saturn", 6), ("uranus", 7), ("neptune", 8)): vec(n, c, "2022-01-01", "2027-06-01", "10d")
vec("earth", "399", "2022-01-01", "2027-06-01", "6h")

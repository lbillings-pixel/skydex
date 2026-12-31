"""The tables of getobs.py carried back to 2013 (JPL Horizons, same settings), for the comparison with images before 2022 (note A27).
usage: getobs13.py <loop/tools> <ref dir> <out dir>"""
import shutil, sys, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
ref, out = Path(sys.argv[2]), Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
for name, cmd, step in (("sun", 10, "10d"), ("jupiter", 5, "10d"), ("saturn", 6, "10d"), ("uranus", 7, "10d"), ("neptune", 8, "10d"), ("earth", 399, "6h")):
    f = out / f"{name}13.txt"
    if not f.exists():
        q = dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="VECTORS", CENTER="'500@0'", START_TIME="'2013-01-01'", STOP_TIME="'2021-12-31'",
                 STEP_SIZE=f"'{step}'", REF_PLANE="FRAME", REF_SYSTEM="ICRF", OUT_UNITS="AU-D", VEC_TABLE="2", CSV_FORMAT="YES", TIME_TYPE="TDB")
        f.write_bytes(fetch.get("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)))
    s = f.read_text()
    if "$$SOE" not in s: print(s[-1500:]); raise SystemExit(name)
    r = [l.split(",") for l in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]; late = (ref / f"{name}.csv").read_text().splitlines(); assert float(r[-1][0]) < float(late[1].split(",")[0])
    (out / f"{name}.csv").write_text("\n".join([late[0]] + [",".join([x[0].strip()] + [repr(float(v)) for v in x[2:8]]) for x in r] + late[1:]) + "\n"); print(name, len(r), "+", len(late) - 1, [l.strip() for l in s.splitlines() if l.startswith("Target body")])
shutil.copyfile(ref / "roman.csv", out / "roman.csv")

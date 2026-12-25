"""Roman's heliocentric position (ICRF, au) from JPL Horizons (-211), hourly. usage: getobs.py <loop/tools> <out.csv>"""
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

q = {"format": "text", "COMMAND": "'-211'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "VECTORS", "CENTER": "'500@10'",
     "START_TIME": "'2026-12-22 12:00'", "STOP_TIME": "'2026-12-27 12:00'", "STEP_SIZE": "'1h'", "REF_PLANE": "FRAME", "REF_SYSTEM": "ICRF",
     "OUT_UNITS": "AU-D", "VEC_TABLE": "2", "CSV_FORMAT": "YES", "TIME_TYPE": "TDB"}
out = Path(sys.argv[2]); raw = out.with_suffix(".raw.txt")
if not raw.exists():
    raw.write_bytes(fetch.get("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)))
s = raw.read_text()
rows = [r.split(",") for r in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
out.write_text("jd_tdb,x,y,z\n" + "".join(",".join(c.strip() for c in (r[0], *r[2:5])) + "\n" for r in rows))
print(len(rows), "rows;", [l for l in s.splitlines() if "Target body" in l or "Center body" in l or "Reference frame" in l or "Trajectory" in l][:6])

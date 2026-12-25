"""Catalogued distant bodies as seen from Roman (JPL Horizons, observer 500@-211): place, distance, 3-sigma place error, and the data behind each orbit.
Bodies: those of JPL's distant list and every SkyBoT body beyond 6 au. usage: horizons.py <loop/tools> <known dir> <skybot.json> <raw dir> <out.json>"""
import json
import re
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

kd, raw = Path(sys.argv[2]), Path(sys.argv[4]); raw.mkdir(parents=True, exist_ok=True)
names = {z[0].strip("()") for f in kd.glob("known_distant_*.json") for z in json.load(open(f))["data_second_pass"]} | {b["Name"] for b in json.load(open(sys.argv[3])) if b["dg (ua)"] > 6}; out = {}
for n in sorted(names):
    f = raw / f"hz211_{n.replace(' ', '_')}.txt"; s = raw / f"sbdb_{n.replace(' ', '_')}.json"
    if not f.exists():
        q = dict(format="text", COMMAND=f"'DES={n};'", OBJ_DATA="YES", MAKE_EPHEM="YES", EPHEM_TYPE="OBSERVER", CENTER="'500@-211'", START_TIME="'2026-12-23 00:00'", STOP_TIME="'2026-12-26 00:00'", STEP_SIZE="'12 h'", QUANTITIES="'1,20,36,37'", ANG_FORMAT="DEG", CSV_FORMAT="YES", EXTRA_PREC="YES")
        f.write_bytes(fetch.get("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)))
    if not s.exists(): s.write_bytes(fetch.get("https://ssd-api.jpl.nasa.gov/sbdb.api?" + urllib.parse.urlencode(dict(sstr=n))))
    t = f.read_text(errors="replace")
    if "$$SOE" not in t: print(n, "NO EPHEMERIS", t[-600:]); continue
    b = t.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines(); head = [h.strip() for h in [l for l in t.split("$$SOE")[0].splitlines() if "R.A." in l and "delta" in l][-1].split(",")]
    rows = [dict(zip(head, [v.strip() for v in l.split(",")])) for l in b]; o = json.loads(s.read_text())["orbit"]
    c = re.search(r"Center body name:.*|Target body name:.*", t); assert "-211" in re.search(r"Center body name:.*", t)[0] or "-211" in re.search(r"Center-site name:.*", t)[0] or "Roman" in t, c
    out[n] = dict(rows=rows, n_obs=o["n_obs_used"], arc_days=o["data_arc"], first=o["first_obs"], last=o["last_obs"], condition=o["condition_code"])
    r = next(q for q in rows if "2026-Dec-24 00:00" in q[head[0]]); print(n, re.search(r"Center body name:.*", t)[0][18:60], "|", {k: v for k, v in r.items() if k and v}, "| obs", o["n_obs_used"], "arc", o["data_arc"], "U", o["condition_code"])
json.dump(out, open(sys.argv[5], "w"), indent=1)

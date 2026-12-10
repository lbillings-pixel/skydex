"""Known-object query: JPL SB Ident (two-pass) with Roman's heliocentric state from Horizons (-211, UT).
Caches one JSON per epoch in k/sbident_<t>.json. Usage: python -I k_known.py t_h [t_h ...]"""
import json, os, sys, urllib.parse, urllib.request
import pandas as pd
sys.path.insert(0, "tools")
from hz import vectors
T0 = pd.Timestamp("2026-09-30T16:20:28.491")
for th in map(float, sys.argv[1:]):
    path = f"k/sbident_{th:05.2f}.json"
    if os.path.exists(path): print("have", path); continue
    t = T0 + pd.Timedelta(hours=th)
    st = vectors("@10", [t.to_julian_date()], units="AU-D", ttype="UT")[0]
    q = {"xobs-hel": ",".join(f"{v:.12f}" for v in st), "obs-time": t.strftime("%Y-%m-%d_%H:%M:%S"), "fov-ra-center": "20-12-45.00",
         "fov-dec-center": "M19-58-21.4", "fov-ra-hwidth": "0.8", "fov-dec-hwidth": "0.6", "two-pass": "true", "mag-required": "false"}
    for attempt in range(3):
        try:
            raw = urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/sb_ident.api?" + urllib.parse.urlencode(q), timeout=900).read()
            r = json.loads(raw); r["_query"] = q; r["_t_h"] = th
            json.dump(r, open(path, "w")); print(path, "n_first", r.get("n_first_pass"), "n_second", r.get("n_second_pass"), flush=True); break
        except Exception as e:
            print("retry", th, repr(e)[:120], flush=True)

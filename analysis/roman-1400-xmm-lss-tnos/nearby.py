"""Known distant bodies in or near the field: which exposures cover their predicted places? Searched (linked) and held-out exposures apart.
JPL bodies from horizons.py (seen from Roman), movers published on Skydex from the match of prior/ (straight line about MJD 61398.2).
usage: nearby.py <run data dir> <skydex result.json> <horizons.json> <out.csv>"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pyarrow.parquet as pq  # noqa: E402
from load import MJD0, mjd, tan  # noqa: E402
from plant import inside, tan_poly  # noqa: E402

D = Path(sys.argv[1]); X = [dict(e, held=False) for e in json.load(open(D / "all" / "all_exp.json"))]; have = {e["file"] for e in X}
for f in sorted((D / "held").glob("r0140001*.parquet")):
    if f.stem in have: continue
    m = {k.decode(): v.decode() for k, v in pq.read_schema(f).metadata.items() if k.startswith(b"roman.meta")}; g = lambda k: m["roman.meta." + k]
    X.append(dict(file=f.stem, t=(mjd(g("exposure.start_time")) + mjd(g("exposure.end_time"))) / 2 - MJD0, poly=np.array(g("wcsinfo.s_region").split()[2:], float).reshape(-1, 2).tolist(), held=True))
P = [tan_poly(e) for e in X]; B = []
for n, h in json.load(open(sys.argv[3])).items():
    r = h["rows"]; k = list(r[0]); t = np.array([i * 0.5 for i in range(len(r))]) + 61397 - MJD0
    assert r[0][k[0]].startswith("2026-Dec-23 00:00") and r[1][k[0]].startswith("2026-Dec-23 12:00")   # MJD 61397.0, 61397.5
    ra, de = ([float(q[next(c for c in k if c.startswith(s))]) for q in r] for s in ("R.A.", "DEC__")); m = r[2]; s = m["SMAA_3sig"]
    B.append(dict(name=n, source="JPL Horizons, observer Roman", ra=float(np.interp(61398.2 - MJD0, t, ra)), dec=float(np.interp(61398.2 - MJD0, t, de)), err="" if "n.a" in s else float(s), n_obs=h["n_obs"], arc=h["arc_days"], pos=lambda q, t=t, ra=ra, de=de: (np.interp(q, t, ra), np.interp(q, t, de))))
RES = json.load(open(sys.argv[2])); names = {q["name"] for q in RES["in_field"]}; RES["named_objects"] = [dict(q, basis="own fit", sigma_arcsec=q["smaj"]) for q in RES["named_objects"] if q["name"] not in names]
for q in RES["in_field"] + RES["named_objects"]:
    if q["basis"] == "planet-y": continue
    c = np.cos(np.radians(q["dec"])); B.append(dict(name=q["name"], source="published on Skydex", ra=q["ra"], dec=q["dec"], err="" if q["sigma_arcsec"] is None else round(3 * q["sigma_arcsec"], 2), n_obs="", arc="", pos=lambda t, q=q, c=c: (q["ra"] + q["vx"] * 24 * (t + MJD0 - 61398.2) / 3600 / c, q["dec"] + q["vy"] * 24 * (t + MJD0 - 61398.2) / 3600)))
out = []
for b in B:
    n = {}; gap = 9e9
    for e, p in zip(X, P):
        a, d = b["pos"](e["t"])
        if abs(a - 35.65) > 5: continue
        x, y = tan(np.array([a]), np.array([d]))
        if inside(p, x, y)[0]: k = "held" if e["held"] else "searched"; n.setdefault(k, set()).add((e["file"][8:11], e["file"].rsplit("_", 1)[-1])); n[k + "_n"] = n.get(k + "_n", 0) + 1
        if not e["held"]:
            for i in range(4):
                u, v = p[i], p[(i + 1) % 4] - p[i]; s = np.clip((np.array([x[0], y[0]]) - u) @ v / (v @ v), 0, 1); gap = min(gap, float(np.hypot(*(u + s * v - [x[0], y[0]]))))
    sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(b["dec"])) * np.sin(np.radians(-4.85)) + np.cos(np.radians(b["dec"])) * np.cos(np.radians(-4.85)) * np.cos(np.radians(b["ra"] - 35.65)), -1, 1)))
    out.append(dict(name=b["name"], source=b["source"], ra_deg=round(b["ra"], 5), dec_deg=round(b["dec"], 5), mjd_utc=61398.2, place_3sigma_arcsec=b["err"], n_obs=b["n_obs"], arc_days=b["arc"], deg_from_field_centre=round(float(sep), 2), searched_exposures=n.get("searched_n", 0), searched_epochs=len(n.get("searched", ())), unsearched_exposures=n.get("held_n", 0), arcsec_to_nearest_searched_edge="" if gap > 1e8 else round(gap)))
# HSC-SXDS-26917: its page gives a, e and the distance in 2015 but no place on the orbit; motion since then from the law of areas
a_, e_, r_ = 47.071, 0.1957, 39.0221; out.append({**dict.fromkeys(out[0], ""), "name": "HSC-SXDS-26917", "source": "published on Skydex; angular motion since 2015 only", "deg_from_field_centre": round(360 * np.sqrt(a_ * (1 - e_ ** 2)) / r_ ** 2 * (61398.2 - 57307.4577) / 365.25, 1), "searched_exposures": 0, "searched_epochs": 0, "unsearched_exposures": 0})
with open(sys.argv[4], "w", newline="\n") as f:
    w = csv.DictWriter(f, out[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(out)
[print(*r.values()) for r in out]

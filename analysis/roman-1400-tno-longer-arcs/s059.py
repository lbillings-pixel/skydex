"""Our positions of R1400-S059 against the table on @WoshuaJolk's page 98au-object, exposure by exposure. usage: s059.py <arcs.json> <detections.csv> <published csv> <out.json>
Exposures are paired by mid-time (within 20 s) and detector where the table names one; separations in arcsec."""
import csv, json, sys
import numpy as np
arcf, detf, pubf, out = sys.argv[1:]; r = next(q for q in json.load(open(arcf))["objects"] if q["id"] == "R1400-S059")
ours = [dict(utc=float(d["mjd_utc_mid"]), ra=float(d["ra_deg"]), dec=float(d["dec_deg"]), name=d["exposure"], part="first") for d in csv.DictReader(open(detf)) if d["id"] == "R1400-S059"] + [dict(utc=h["utc"], ra=h["ra"], dec=h["dec"], name=h["file"], part="later") for h in r["hits"]]
pub = list(csv.DictReader(l for l in open(pubf) if not l.startswith("#"))); cols = list(pub[0]); f = lambda *names: next(c for n in names for c in cols if n in c.lower()); ct, cr, cd = f("mjd"), f("ra"), f("dec"); pairs, alone = [], []; used = set()
for p in pub:
    k = [i for i, o in enumerate(ours) if abs(o["utc"] - float(p[ct])) * 86400 < 20]
    if len(k) != 1: alone.append({c: p[c] for c in cols} | {"n_ours": len(k), "missed_by_us": [m["file"] for m in r["miss"] if abs(m["utc"] - float(p[ct])) * 86400 < 20]}); continue
    o = ours[k[0]]; used.add(k[0]); dx = (o["ra"] - float(p[cr])) * np.cos(np.radians(o["dec"])) * 3600; dy = (o["dec"] - float(p[cd])) * 3600; pairs.append(dict(name=o["name"], part=o["part"], utc=o["utc"], dt_s=(o["utc"] - float(p[ct])) * 86400, dx=float(dx), dy=float(dy), sep=float(np.hypot(dx, dy))))
res = dict(columns=[ct, cr, cd], published=len(pub), ours=len(ours), common=len(pairs), median_sep={q: float(np.median([p["sep"] for p in pairs if p["part"] == q])) if any(p["part"] == q for p in pairs) else None for q in ("first", "later")}, max_sep=max((p["sep"] for p in pairs), default=None), pairs=pairs, only_published=alone, only_ours=[o["name"] for i, o in enumerate(ours) if i not in used])
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))

"""Can NEOWISE or ZTF follow star 10632? Offsets and brightness of what they list around it (exploratory, after the red team's first review).
Gaia DR4 neighbour: position from the prior-claim check. usage: lowres.py <neowise_star.csv> <ztf_star.csv> <out.json>"""
import csv, json, math, sys
from statistics import median
RA, DE, GA = 23.471477, 30.644125, (23.471086712516126, 30.644258375618286); off = lambda a, d, p: math.hypot((a - p[0]) * math.cos(math.radians(DE)), d - p[1]) * 3600
r = [q for q in csv.DictReader(open(sys.argv[1])) if q["w1mpro"]]; r.sort(key=lambda q: float(q["mjd"])); S = [[r[0]]]
for q in r[1:]: S[-1].append(q) if float(q["mjd"]) - float(S[-1][-1]["mjd"]) < 60 else S.append([q])
s = [median(off(float(q["ra"]), float(q["dec"]), (RA, DE)) for q in v) for v in S]; w = median(float(q["w1mpro"]) for q in r); z = list(csv.DictReader(open(sys.argv[2]))); f = lambda p: median(off(float(q["ra"]), float(q["dec"]), p) for q in z)
out = dict(neowise_detections=len(r), seasons=len(S), first=round(2000 + (float(r[0]["mjd"]) - 51544.5) / 365.25, 1), last=round(2000 + (float(r[-1]["mjd"]) - 51544.5) / 365.25, 1), season_offset_arcsec=[round(min(s), 1), round(max(s), 1)], w1=round(w, 2), w1_mJy=round(309.54e3 * 10 ** (-.4 * w), 2),
           ztf_detections=len(z), ztf_filters=sorted({q["filtercode"] for q in z}), ztf_offset_from_star=round(f((RA, DE)), 2), ztf_offset_from_gaia_neighbour=round(f(GA), 2), gaia_neighbour_offset=round(off(*GA, (RA, DE)), 2))
json.dump(out, open(sys.argv[3], "w"), indent=1); print(json.dumps(out))

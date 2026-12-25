"""Small tables for star 10632 from the raw replies: UKIRT K, H, J (Javadi et al. 2011, VizieR J/MNRAS/411/263), the UKIRT Hemisphere Survey K of 2018, the Spitzer light curve per visit, single Webb exposures.
usage: tables.py <ukirt_lc.tsv> <uhs_detection.csv> <spitzer lc.json> <single.log> <outdir>"""
import csv, json, math, re, sys
from pathlib import Path
from statistics import median
O = Path(sys.argv[5]); RA, DE = 23.47148, 30.64413
def save(n, head, rows):
    with open(O / n, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(head); w.writerows(rows)
    print(n, len(rows), "rows")
T = [l.split("\t") for l in open(sys.argv[1], encoding="utf-8", errors="replace").read().splitlines() if l and not l.startswith("#")][3:]
R = [("UKIRT/UIST", r[2].strip(), round(float(r[1]) + 2450000 - 2400000.5, 3), float(r[3])) for r in T]
near = [r for r in csv.DictReader(open(sys.argv[2])) if math.hypot((float(r["ra"]) - RA) * .8605, float(r["dec"]) - DE) * 3600 < .6]
assert len(near) == 1; R.append(("UHS DR3", {"5": "K", "3": "J", "4": "H"}[near[0]["filterID"]], round(float(near[0]["mjdObs"]), 3), round(float(near[0]["aperMag3"]), 3)))
save("nearinfrared.csv", ["source", "band", "mjd", "mag"], sorted(R, key=lambda r: (r[1], r[2])))
V = {}
for r in json.load(open(sys.argv[3])): V.setdefault((r["ch"], round(r["mjd"] / 3)), []).append(r)
S = []
for (ch, _), v in sorted(V.items()):
    if len(v) >= 2: S.append(({"1": "3.6", "2": "4.5"}[ch], round(sum(r["mjd"] for r in v) / len(v), 2), round(median(r["mag"] for r in v), 3), len(v)))
save("spitzer.csv", ["micron", "mjd", "mag", "exposures"], S)
save("spitzer_single.csv", ["micron", "mjd", "mag"], [({"1": "3.6", "2": "4.5"}[ch], round(v[0]["mjd"], 2), round(v[0]["mag"], 3)) for (ch, _), v in sorted(V.items()) if len(v) == 1])  # visits with one exposure: not used in the fits of the page
L = re.findall(r"^(f\w+) (jw\S+?)_cal\.fits MJD ([\d.]+): .*?(\d+) neighbours, median (\S+), scatter (\S+) \| star 10632 change since Hubble (\S+) mag", open(sys.argv[4]).read(), re.M)
save("single_exposures.csv", ["filter", "exposure", "mjd", "neighbours", "median_neighbours", "scatter_neighbours", "star_change_since_hubble"], L)

"""Flux of star 10632 at 1.5 micron in October 2003 (J and K of one night, no H), and how far a straight line between J and K misses H where H was measured.
Dates with all three bands: UKIRT 2005 and 2006 (J, H, K nearest in time), 2MASS 1997. Zero points: 2MASS (1594, 1024, 667 Jy) and MKO (1530, 1019, 631 Jy) for UKIRT, 2MASS for 2MASS. Added after the first final review. The level of December 2026 is the flux of January 2024 and the fade against the neighbours since then, so an offset between the two images does not enter (corrected after the second final review).
usage: level15.py <nearinfrared.csv> <fluxes.csv> <2MASS reply with date.tsv> <out.json> <webb_pairs.csv>"""
import csv, json, math, sys
from statistics import median
N = [(r["band"], float(r["mjd"]), float(r["mag"])) for r in csv.DictReader(open(sys.argv[1])) if r["source"] == "UKIRT/UIST"]; F = {r["band"]: float(r["flux_uJy"]) for r in csv.DictReader(open(sys.argv[2])) if r["epoch"] == "2022-24"}
W = [(r["role"], 2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"]))) for r in csv.DictReader(open(sys.argv[5])) if r["filter_old"] == "F150W" and float(r["flux_new_uJy"]) > 0]; fade = next(x for a, x in W if a == "star") - median(x for a, x in W if a == "neighbour")
L = [l.split("\t") for l in open(sys.argv[3]).read().splitlines() if l and not l.startswith("#")]; M = dict(zip(L[0], [q.strip() for q in L[3]])); assert M["2MASS"] == "01335316+3038389"
Z = {"2MASS": (1594, 1024, 667), "MKO": (1530, 1019, 631)}; f = lambda z, m: z * 1e6 * 10 ** (-.4 * m)
def line(z, j, k, l): a, b = f(z[0], j), f(z[2], k); return a * (l / 1.25) ** (math.log(b / a) / math.log(2.2 / 1.25))
near = lambda b, t: min((abs(q[1] - t), q[2]) for q in N if q[0] == b)[1]; miss = {}
for t, h in [(q[1], q[2]) for q in N if q[0] == "H"]:
    for n, z in Z.items(): miss[f"UKIRT MJD {t:.0f}, {n} zero points"] = round(2.5 * math.log10(f(z[1], h) / line(z, near("J", t), near("K", t), 1.63)), 2)
miss["2MASS " + M["Date"]] = round(2.5 * math.log10(f(Z["2MASS"][1], float(M["Hmag"])) / line(Z["2MASS"], float(M["Jmag"]), float(M["Kmag"]), 1.63)), 2)
j = min(q[1:] for q in N if q[0] == "J"); k = min(q[1:] for q in N if q[0] == "K"); assert abs(j[0] - k[0]) < 1; e = [line(z, j[1], k[1], 1.501) for z in Z.values()]; lo, hi = min(e), max(e) * 10 ** (.4 * max(miss.values())); below = [fade + 2.5 * math.log10(x / F["F150W"]) for x in (lo, hi)]
out = dict(night=j[0], straight_line_uJy=[round(x) for x in sorted(e)], line_too_faint_at_H_mag=miss, range_uJy=[round(lo), round(hi)], dec2026_below_mag=[round(x, 2) for x in below], tmass=dict(date=M["Date"], J=float(M["Jmag"]), H=float(M["Hmag"]), K=float(M["Kmag"]))); json.dump(out, open(sys.argv[4], "w"), indent=1); print(json.dumps(out, indent=1))

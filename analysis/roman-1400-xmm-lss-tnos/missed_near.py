"""What lies at the predicted places of the accepted search-field objects that no unused exposure showed? One line per object and exposure:
the catalogued source nearest to the predicted path, and whether it is fixed (same place in a searched exposure of another epoch).
usage: missed_near.py <table.npz> <checks.json> <linked cat dir> <held-out cat dir> <held_final.json> <objects.csv> <out.csv>"""
import csv
import json
import sys

import numpy as np

a = sys.argv[1:]; sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0]); sys.argv = ["x", a[0], a[1], a[2], a[3], "none"]
import heldout as h  # noqa: E402

C = json.load(open(a[1])); O = list(csv.DictReader(open(a[5]))); E = {e["file"]: e for e in h.exposures()}; out = []
near = lambda z, q, k1, k2: min(z, key=lambda r: abs(float(r[k1]) - q["ra"]) + abs(float(r[k2]) - q["dec"]))
for q in json.load(open(a[4])):
    if q["set"] != "search" or len(q["exposures"]) < 2 or any(e["hit"] for e in q["exposures"]): continue
    r, o = near(C, q, "ra", "dec"), near(O, q, "ra_deg", "dec_deg"); _, F = h.fits(np.array(r["rows"]))
    for z in q["exposures"]:
        e = E[z["file"]]; tt = e["t"] - h.L.tref; ob = (h.observer([e["t"]])[0] - h.O0)[0]; P = np.array([[f[0][0] + f[0][1] * tt - g * ob[0], f[1][0] + f[1][1] * tt - g * ob[1]] for _, g, f in F])
        c = h.table(e["path"]); d = np.hypot(c["x"][:, None] - P[:, 0], c["y"][:, None] - P[:, 1]).min(1); j = int(np.nanargmin(d))
        out.append([o["id"], z["file"], z["radius"], round(float(d[j]), 2), round(float(31.4 - 2.5 * np.log10(c["psf_flux"][j])), 2), int(h.stationary(c["x"][j], c["y"][j], None))])
out.sort()
with open(a[6], "w", newline="\n") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(["id", "exposure", "search_radius_arcsec", "nearest_source_arcsec", "nearest_source_ab", "nearest_source_is_fixed"]); w.writerows(out)
print(len(out), "exposures of", len({q[0] for q in out}), "objects")

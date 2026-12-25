"""Fluxes of star 10632 by date in one table, and the light between two wavelengths (straight lines in log wavelength - log nu F_nu, distance 0.86 Mpc).
The table holds the fluxes as measured. For the light, December 2026 fluxes in the filters used at both dates are first put on the scale of the earlier images (median of the neighbours in webb_pairs.csv); added after the second final review.
usage: fluxes.py <sed.txt> <old.txt> <nearinfrared.csv> <spitzer catalogue reply (Khan et al. 2015, J/ApJS/219/42)> <fluxes.csv> <light.json> <webb_pairs.csv>"""
import csv, json, math, re, sys
from statistics import median
rd = lambda p: open(p, encoding="utf-8", errors="replace").read(); R = []
W = {"F090W": .903, "F150W": 1.501, "F200W": 1.989, "F212N": 2.120, "F335M": 3.365, "F360M": 3.621, "F430M": 4.280, "F444W": 4.421, "F770W": 7.639, "F1000W": 9.953, "F2100W": 20.795}  # pivot wavelengths
N = [r for r in csv.DictReader(open(sys.argv[3])) if r["source"] == "UKIRT/UIST"]
for b, z, l in (("J", 1594., 1.25), ("H", 1024., 1.63), ("K", 667., 2.2)): R.append(("2003-07", "UKIRT median", b, l, z * 1e6 * 10 ** (-.4 * median(float(r["mag"]) for r in N if r["band"] == b))))
L = [l.split("\t") for l in rd(sys.argv[4]).splitlines() if l and not l.startswith("#")]; k = dict(zip([q.strip() for q in L[0]], [q.strip() for q in L[3]]))
for c, z, l in (("3.6mag", 280.9, 3.55), ("4.5mag", 179.7, 4.49)): R.append(("2003-07", "Spitzer mean", c[:3], l, z * 1e6 * 10 ** (-.4 * float(k[c]))))
for b, m, f in re.findall(r"^row 10632 (F\w+)\s+MJD (\S+) \S+\s+([\d.]+) \+-", rd(sys.argv[2]), re.M): R.append(("2022-24", f"Webb MJD {float(m):.0f}", b, W[b], float(f)))
for b, f in re.findall(r"^\s+(f\d+\w) o00\d:\s+([\d.]+)", rd(sys.argv[1]).split("== row 5370")[0], re.M): R.append(("Dec 2026", "Webb 9622", b.upper(), W[b.upper()], float(f)))
R.sort(key=lambda r: (["2003-07", "2022-24", "Dec 2026"].index(r[0]), r[3]))
with open(sys.argv[5], "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow("epoch source band micron flux_uJy".split()); w.writerows((*r[:4], f"{r[4]:.4g}") for r in R)
P = {}
for r in csv.DictReader(open(sys.argv[7])):
    if r["filter_old"] == r["filter_new"] and r["role"] == "neighbour" and float(r["flux_new_uJy"]) > 0: P.setdefault(r["filter_new"], []).append(2.5 * math.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"])))
low = {b: median(v) for b, v in P.items()}  # how much fainter the neighbours read in December 2026
def light(ep, a, b):
    p = {}
    for r in csv.DictReader(open(sys.argv[5])):
        if r["epoch"] == ep: p.setdefault(float(r["micron"]), []).append(float(r["flux_uJy"]) * (10 ** (.4 * low.get(r["band"], 0)) if ep == "Dec 2026" else 1))
    x = sorted(p); y = [math.log(sum(p[l]) / len(p[l]) * 1e-29 * 2.998e14 / l) for l in x]; u = [math.log(l) for l in x]
    def g(t): j = max(0, min(len(u) - 2, sum(v <= t for v in u) - 1)); return math.exp(y[j] + (y[j + 1] - y[j]) * (t - u[j]) / (u[j + 1] - u[j]))
    n = 2000; h = (math.log(b) - math.log(a)) / n; s = sum(g(math.log(a) + (i + .5) * h) for i in range(n)) * h; return s * 4 * math.pi * (0.86 * 3.0857e24) ** 2 / 3.828e33
o = {f"L_1.5_4.4_{e}": round(light(e, 1.501, 4.421 if e != "Dec 2026" else 4.421)) for e in ("2003-07", "2022-24", "Dec 2026")}; o.update({f"L_1.5_7.6_{e}": round(light(e, 1.501, 7.639)) for e in ("2022-24", "Dec 2026")}); o["L_7.6_20.8_Dec 2026"] = round(light("Dec 2026", 7.639, 20.795)); o["L_0.9_20.8_Dec 2026"] = round(light("Dec 2026", .903, 20.795))
o["factor_1.5_4.4_2003-07_to_Dec 2026"] = round(o["L_1.5_4.4_2003-07"] / o["L_1.5_4.4_Dec 2026"], 1); o["factor_1.5_7.6_2022-24_to_Dec 2026"] = round(o["L_1.5_7.6_2022-24"] / o["L_1.5_7.6_Dec 2026"], 1); o["dec2026_neighbours_read_fainter_mag"] = {b: round(v, 3) for b, v in sorted(low.items())}; json.dump(o, open(sys.argv[6], "w"), indent=1); print(json.dumps(o, indent=1))

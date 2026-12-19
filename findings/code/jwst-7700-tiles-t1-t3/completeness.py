"""Completeness of the whole chain (link cuts, held-out, forced photometry) for simulated TNOs spread over the tile, edges and gaps included.

usage: completeness.py <proc_dir> <aperture_corr.json> <out.json> [suffixes, default _inj1 _inj2]
Recovered = one accepted link within 0.1 arcsec of the object in every epoch. Magnitudes are aperture corrected.
"""
import json
import math
import sys


def mean_pos(o, k):
    s = slice(16 * k, 16 * k + 16); return sum(o["ra"][s]) / 16, sum(o["dec"][s]) / 16


def main():
    proc, ap, out = sys.argv[1:4]; tags = sys.argv[4:] or ["_inj1", "_inj2"]; ap = json.load(open(ap))["summary"]["median"]; rows, un, q = [], 0, []
    for tag in tags:
        inj = json.load(open(f"{proc}/{tag.replace('_inj', 'inject')}.json")); L = [r for r in json.load(open(f"{proc}/checks{tag}.json")) if r["accepted"]]; used = set()
        for o in inj:
            P = [mean_pos(o, k) for k in range(3)]; hit = None
            for i, r in enumerate(L):
                if all(math.hypot((r["ra"][k] - P[k][0]) * math.cos(math.radians(P[k][1])), r["dec"][k] - P[k][1]) * 3600 < 0.1 for k in range(3)):
                    hit = r; used.add(i)
            rows.append([round(o["mag"] - ap, 3), round(o["dist"], 2), min(o["nexp"]), hit is not None, o["nexp"][1]])
            if hit and hit["joint"] < 35:
                q.append(hit["dist"] / o["dist"])
        un += len(L) - len(used)
    res = {}
    for name, f in (("all", lambda r: True), ("on_detector_middle_epoch", lambda r: r[4] >= 8), ("eight_exposures_per_epoch", lambda r: r[2] >= 8)):
        tab = []
        for i in range(8):
            lo = 26.5 + i / 2; s = [r[3] for r in rows if lo <= r[0] < lo + 0.5 and f(r)]; tab.append(dict(lo=lo, hi=lo + 0.5, n=len(s), recovered=sum(s)))
        mid = [(t["lo"] + 0.25, t["recovered"] / t["n"]) for t in tab if t["n"] >= 10]; m50 = next((a + (p - 0.5) / (p - c) * (b - a) for (a, p), (b, c) in zip(mid, mid[1:]) if p >= 0.5 > c), None)
        res[name] = dict(bins=tab, m50=m50); print(name, "50% at", m50 and round(m50, 2), [(t["lo"], t["n"], round(t["recovered"] / max(t["n"], 1), 2)) for t in tab])
    q.sort(); g = lambda p: q[min(int(p * len(q)), len(q) - 1)]; d = dict(n=len(q), p025=g(.025), p16=g(.16), p50=g(.5), p84=g(.84), p975=g(.975)) if q else None
    json.dump(dict(**res, unmatched=un, n=len(rows), distance_ratio=d, rows=rows), open(out, "w")); print("injected", len(rows), "unmatched accepted links", un, "distance ratio", d)


if __name__ == "__main__":
    main()

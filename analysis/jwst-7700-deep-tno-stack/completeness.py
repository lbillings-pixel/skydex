"""Tile completeness at the raised joint S/N cut (amendment A5), from the 16 injection batches of 75.

usage: completeness.py <proc_dir> <aperture_corr.json> <heldout_inj.json> <out.json>
Magnitudes are aperture corrected and the 0.3 arcsec held-out rule is applied (amendment A7). Only objects that stay on one detector were injected.
An injected object counts as recovered if one accepted link lies within 0.1 arcsec of it in all three epochs.
"""
import json
import math
import sys

CUT = 12.0
DET = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]


def mean_pos(o, k):
    s = slice(16 * k, 16 * k + 16); return sum(o["ra"][s]) / 16, sum(o["dec"][s]) / 16


def main():
    proc, ap, held, out = sys.argv[1:5]; rows, un = [], 0; ap = json.load(open(ap))["summary"]["median"]; H = {(r["det"], r["tag"], tuple(r["idx"])): max(r["miss"]) < 0.3 for r in json.load(open(held))["links"]}
    for d in DET:
        for b in (1, 2):
            inj = json.load(open(f"{proc}/{d}_inject{b}.json"))
            L = [r for r in json.load(open(f"{proc}/{d}_inj{b}_links.json")) if r["joint"] >= CUT and r["dmag"] < 0.75 and min(r["sn"]) >= 5 and H.get((d, f"_inj{b}", tuple(r["idx"])), True)]
            used = set()
            for o in inj:
                P = [mean_pos(o, k) for k in range(3)]; hit = False
                for i, r in enumerate(L):
                    if all(math.hypot((r["ra"][k] - P[k][0]) * math.cos(math.radians(P[k][1])), r["dec"][k] - P[k][1]) * 3600 < 0.1 for k in range(3)):
                        hit = True; used.add(i)
                rows.append([d, round(o["mag"] - ap, 3), round(o["dist"], 1), hit])
            un += len(L) - len(used)
    tab = []
    for i in range(9):
        lo = 26 + i / 2; s = [r[3] for r in rows if lo <= r[1] < lo + 0.5]; tab.append(dict(lo=lo, hi=lo + 0.5, n=len(s), recovered=sum(s)))
        print(lo, len(s), round(sum(s) / len(s), 3))
    mid = [(t["lo"] + 0.25, t["recovered"] / t["n"]) for t in tab]; m50 = None
    for (a, p), (c, q) in zip(mid, mid[1:]):
        if p >= 0.5 > q:
            m50 = a + (p - 0.5) / (p - q) * (c - a)
    print("injected", len(rows), "cut", CUT, "50% magnitude", m50 and round(m50, 2), "accepted links not matched to an injected object", un)
    json.dump(dict(cut=CUT, bins=tab, m50=m50, unmatched=un, rows=rows), open(out, "w"))


if __name__ == "__main__":
    main()

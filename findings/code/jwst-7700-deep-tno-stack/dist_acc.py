"""Distance accuracy on injected objects with joint S/N like the candidates' (12 to 35), and the searched area. usage: dist_acc.py <proc_dir> <out.json>"""
import json, math, sys
DET = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]; P, out = sys.argv[1:3]; q = []; held = 0
for d in DET:
    for b in (1, 2):
        I = json.load(open(f"{P}/{d}_inject{b}.json"))
        for r in json.load(open(f"{P}/{d}_inj{b}_links.json")):
            if not (12 <= r["joint"] < 35 and r["dmag"] < .75 and min(r["sn"]) >= 5): continue
            for o in I:
                if all(math.hypot((r["ra"][k] - sum(o["ra"][16*k:16*k+16]) / 16) * math.cos(math.radians(r["dec"][k])), r["dec"][k] - sum(o["dec"][16*k:16*k+16]) / 16) * 3600 < .1 for k in range(3)): q.append(r["dist"] / o["dist"])
q.sort(); g = lambda p: q[min(int(p * len(q)), len(q) - 1)]
area = 8 * (2048 * 0.0307 / 60) ** 2
R = dict(n=len(q), p16=g(.16), p50=g(.5), p84=g(.84), p025=g(.025), p975=g(.975), area_arcmin2=area); json.dump(R, open(out, "w")); print({k: round(v, 4) for k, v in R.items()})

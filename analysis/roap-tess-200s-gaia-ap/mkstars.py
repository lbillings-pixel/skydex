"""Star list for pixels.py: every class A star, the two latest searched sectors plus the first three unsearched ones, and the one class B star with
an unsearched sector. Writes stars.json and prediction.json. usage: mkstars.py <data_dir> <results_dir>"""
import json, sys
D, O = sys.argv[1:3]; T = {t["tic"]: t for t in json.load(open(D + "/targets.json"))}; R = {r["tic"]: r for r in json.load(open(D + "/s_targets.json"))}; C = json.load(open(D + "/classes.json")); S, P = {}, {}
for k in sorted({o["tic"] for o in C if o["cls"] != "rejected"}):
    used = [s[0] for s in R[k]["sectors"]]; new = [s for s in T[k]["sectors"] if s not in used][:3]; A = [o["f"] for o in C if o["tic"] == k and o["cls"] == "A"]; f = A or [o["f"] for o in C if o["tic"] == k]
    if not A and not new:
        continue
    S[k] = [T[k]["ra"], T[k]["dec"], f, sorted(used[-2:] + new)]
    if new:
        P[k] = dict(frequencies=f, unsearched_sectors=new, cls="A" if A else "B")
json.dump(S, open(O + "/stars.json", "w")); json.dump(P, open(O + "/prediction.json", "w"), indent=0)
print("stars", len(S), "cutouts", sum(len(v[3]) for v in S.values())); print(json.dumps(P))

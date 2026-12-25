"""Score the image judge's answers against the key. usage: judge_score.py <answers.txt> <key.json>"""
import json, sys
K = {k["picture"]: k for k in json.load(open(sys.argv[2]))}; n = {}
for l in open(sys.argv[1], encoding="utf-8").read().splitlines()[1:]:
    p = [q.strip() for q in l.split("|")]; k = K[int(p[0])]; later = "A" if k["A"] == "later" else "B"
    v = "same" if p[1] == "same" else "fainter at the later date" if p[1] == f"{later} fainter" else "gone at the later date" if p[1] == f"gone in {later}" else "other: " + p[1]
    n.setdefault(k["kind"], []).append((v, "point " + p[2].split(" ")[0], "neighbours " + p[3]))
for k in sorted(n): print(k, len(n[k]), n[k])

"""Score the blind image check by docs/prereg_images.md. usage: score.py <judge.txt> <img_key.json> <survivors.json> <out.json>"""
import json, sys
from collections import Counter
J = {l.split("|")[0]: l.rstrip("\n").split("|") for l in open(sys.argv[1], encoding="utf8") if l.strip()}; K = json.load(open(sys.argv[2])); S = {r["video_row"]: r for r in json.load(open(sys.argv[3]))["rows"]}; assert set(J) == set(K)
g = {k: Counter(J[n][3] for n in K if K[n]["kind"] == k) for k in ("survivor", "moving control", "still control")}; big = [n for n in K if K[n]["kind"] == "moving control" and K[n]["offset"] > .5]
a = sum(J[n][3] == "moved" for n in big) / len(big) if big else None; still = [n for n in K if K[n]["kind"] == "still control"]; b = sum(J[n][3] == "moved" for n in still) / len(still); rows = []
for n in K:
    if K[n]["kind"] != "survivor": continue
    j = J[n]; r = S[K[n]["vid"]]; drop = j[1] == "no" or j[2] == "no" or j[3] == "not moved"; rows.append(dict(item=int(n), video_row=K[n]["vid"], ra=r["ra_video"], dec=r["dec_video"], J=round(r["J_eso"], 2), offset=round(K[n]["offset"], 2), q1=j[1], q2=j[2], q3=j[3], note=j[5], dropped=drop))
rows.sort(key=lambda r: r["J"]); o = dict(counts={k: dict(v) for k, v in g.items()}, big_movers=len(big), big_movers_called_moved=a, still_called_moved=b, check_works=None if a is None else a >= .8 and b <= .1, kept=sum(not r["dropped"] for r in rows), rows=rows)
json.dump(o, open(sys.argv[4], "w"), indent=1); print({k: v for k, v in o.items() if k != "rows"})
for r in rows: print(*r.values(), sep=" | ")
for n in K:
    if K[n]["kind"] == "moving control" and J[n][3] != "moved": print("moving control not called moved", n, K[n]["offset"], J[n])

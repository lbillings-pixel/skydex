"""Where the links of the shuffled searches that note A22 counts as false lie (a description; the counts of shuffle25.json stay): largest distance in 2024 from the target's own kept 2024 path, accepted or only possible (S054), and the accepted links' 2025 scores against all 110 chance searches.
usage: shufflewho.py <data dir> <results dir>   -> shufflewho.json"""
import json, sys
from pathlib import Path
import numpy as np
D, OUT = Path(sys.argv[1]), Path(sys.argv[2]); sys.argv = ["link.py", str(D), str(OUT), "shuffle", "R1400-D014"]; sys.path.insert(0, str(Path(__file__).parent)); import link, orbit as o
link.committed(OUT / "shuffle25.json"); Z = json.load(open(OUT / "shuffle25.json")); O = {z["id"]: z for z in json.load(open(D / "step1.json"))["objects"]}; res = dict(false=[], accepted=[])
for t in Z["targets"]:
    i = t["id"]; V = json.load(open(link.name("open24", i))); R = json.load(open(link.name("shuffle25", i)))["res"]; N = json.load(open(link.name("null25", i))); bad = [k for k in t["kept"] if "ambiguous" not in k and not k["on_object"]]
    if V["accepted"]: c = V["peaks"][V["kept"]["A17"]]; b = np.array([*N["best"], *(r["best"] for r in R)]); res["accepted"].append(dict(id=i, s25=c["score"], T25=t["T25"], T25_shuffled=t["T25_shuffled"], highest_shifted=t["shifted_highest"], highest_shuffled=t["highest"], chance_at_or_above=int((b >= c["score"]).sum()), chance_searches=len(b)))
    if not bad: continue
    link.oid = i; link.q = O[i]; link.p0, link.C0i = np.array(O[i]["p"]), np.linalg.inv(np.array(O[i]["cov"])); S = link.season(2024, "red2024"); P = lambda c: o.path(link.final24(S, c), S.B, S.ut, S.ob, S.R)[0]; own = P(V["peaks"][V["kept"]["A17"]])
    for k in bad:
        c = next(x for x in R[k["order"]]["peaks"] if x["score"] == k["s25"]); d = np.hypot(*(P(c) - own).T); res["false"].append(dict(id=i, way=k["way"], order=k["order"], s25=k["s25"], s24=k["s24"], own_s24=V["peaks"][V["kept"]["A17"]]["d24"]["score"], median=float(np.median(d)), largest=float(d.max()), searched_region_2024=[round(float(3 * a), 1) for a in S.amp[S.act]]))
(OUT / "shufflewho.json").write_text(json.dumps(res, indent=0) + "\n", newline="\n")
for k in ("false", "accepted"):
    for r in res[k]: print(k, {a: (round(b, 2) if isinstance(b, float) else b) for a, b in r.items()})

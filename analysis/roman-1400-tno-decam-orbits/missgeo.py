"""geometry only (no score is computed): how far the stored peaks of planted 2025 objects lie from the planted path. usage: missgeo.py <code dir> <data dir> <results dir> <short id> <dm>"""
import json, sys
import numpy as np
code, data, out, i, dm = sys.argv[1:]; sys.argv = ["link.py", data, out, "none", f"R1400-{i}"]; sys.path.insert(0, code)
import link as L
S = L.season(2025, "red2025"); Mi = np.linalg.inv(S.M); R = json.load(open(f"{out}/R1400-{i}_plant25_dm{dm}.json"))["res"]; T = {z["k"]: z for z in json.load(open(f"{data}/tr25_{i}_{dm}.json"))}
n = {"within 1": 0, "1 to 2": 0, "beyond 2": 0}
for r in R:
    ut = (Mi @ (np.array(T[r["k"]]["p"]) - S.p))[S.act]; d = []
    for v, u in r["peaks"]: P = np.einsum("nt,jtp->njp", S.feats(np.array([u, ut])), S.pc) * .263; q = np.hypot(*(P[0] - P[1]).T); d.append((round(float(q.max()), 2), round(float(np.median(q)), 2), round(v, 2)))
    b = min(d, key=lambda x: x[0]); n["within 1" if b[0] < 1 else "1 to 2" if b[0] <= 2 else "beyond 2"] += 1
    if r["rank"] is None and r["truth"] > 4.5: print("k", r["k"], "true score %.2f" % r["truth"], "nearest peak: largest distance %.2f, median %.2f arcsec, score %.2f" % b, "| top peak", d[0])
print(i, "dm", dm, "nearest peak, largest distance over the exposures:", n, "| counted as found:", sum(r["rank"] is not None for r in R))

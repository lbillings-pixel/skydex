"""Do any of the 178 objects match a catalogued body, with their longer arcs? The fitted orbit gives each object's place at the time of every reply (JPL small-body identification, from Roman; SkyBoT, from the Earth's centre).
A match: within 60 arcsec or 3 sigma of the predicted place, the rate within 0.4 arcsec/h. The 7 known objects of the first page are the control. usage: bodies.py <ref dir> <replies dir> <arcs_178.json> <arcs_known.json> <out.json>"""
import glob, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
R = o.Ref(sys.argv[1]); A = [(r, "candidate") for r in json.load(open(sys.argv[3]))["objects"]] + [(r, "known") for r in json.load(open(sys.argv[4]))["objects"]]
def deg(s, h):
    s = s.replace("'", " ").replace('"', "").replace(":", " ").split(); g = -1 if s[0].startswith("-") else 1; return g * (abs(float(s[0])) + float(s[1]) / 60 + float(s[2]) / 3600) * (15 if h else 1)
def places(m, geo):
    """ra, dec, rate (arcsec/h), sigma (arcsec) of every object at m, seen from Roman or the Earth's centre"""
    u = np.array([m, m + 1 / 24]); ob = R.f["earth"](u + o.UTC2TDB) if geo else R.roman(u); out = []
    for r, _ in A:
        p, B = np.array(r["p"]), np.array(r["B"]); q = o.path(p, B, u, ob, R)[0]; J = o.jac(p, B, u[:1], ob[:1], R)[0]; ra, de = o.sky(q, B); out.append((ra[0], de[0], (q[1] - q[0])[0], (q[1] - q[0])[1], float(np.sqrt(np.linalg.eigvalsh(J @ np.array(r["cov"]) @ J.T)[-1]))))
    return np.array(out)
hits, asked = {}, []
for f in sorted(glob.glob(sys.argv[2] + "/*.json")):
    n = Path(f).stem; m = float(n.rsplit("_", 1)[1]); j = json.load(open(f)); jpl = n.startswith("jpl")
    b = [(x[0].strip(), deg(x[1], 1), deg(x[2], 0), float(x[7]), float(x[8])) for x in j["data_second_pass"]] if jpl else [(x["Name"], deg(x["RA (hms)"], 1), deg(x["DEC (dms)"], 0), x["dRA (arcsec/h)"], x["dDEC (arcsec/h)"]) for x in j]
    P = places(m, not jpl); asked.append(dict(reply=n, bodies=len(b)))
    for nm, ra, de, vr, vd in b:
        d = np.hypot((P[:, 0] - ra) * np.cos(np.radians(de)), P[:, 1] - de) * 3600; k = np.where((d < np.maximum(60, 3 * P[:, 4])) & (np.hypot(P[:, 2] - vr, P[:, 3] - vd) < 0.4))[0]
        for i in k: hits.setdefault((A[i][0]["id"], A[i][1], nm), []).append([n, round(float(d[i]), 1), round(float(P[i, 4]), 2)])
res = dict(replies=asked, candidates=sum(k == "candidate" for _, k in A), candidate_matches=[[*k, v] for k, v in hits.items() if k[1] == "candidate"], known_matches=[[k[0], k[2], v] for k, v in hits.items() if k[1] == "known"])
json.dump(res, open(sys.argv[5], "w"), indent=1); print(json.dumps(res, indent=1))

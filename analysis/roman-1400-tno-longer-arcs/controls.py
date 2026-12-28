"""The two controls against their registered conditions.
usage: controls.py <ref dir> <frozen step1.json> <arcs of the 25> <arcs of the known objects> <published known.csv> <horizons.json> <out.json>"""
import csv, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
ref, s1, a25, akn, knf, hzf, outf = sys.argv[1:]; R = o.Ref(ref); Z = {}
S = {r["id"]: r for r in json.load(open(s1))["objects"]}; N = {r["id"]: r for r in json.load(open(a25))["objects"]}; assert set(S) == set(N); diff, sep, dd = [], [], []
for i in S:
    a, b = {h["file"]: h for h in S[i]["hits"]}, {h["file"]: h for h in N[i]["hits"]}
    if set(a) != set(b): diff.append([i, sorted(set(a) - set(b)), sorted(set(b) - set(a))])
    sep += [3600e3 * np.hypot((a[f]["ra"] - b[f]["ra"]) * np.cos(np.radians(a[f]["dec"])), a[f]["dec"] - b[f]["dec"]) for f in set(a) & set(b)]; dd.append(1 / S[i]["p"][2] - 1 / N[i]["p"][2])
Z["same_matches"] = dict(objects=len(S), frozen=sum(len(r["hits"]) for r in S.values()), now=sum(len(r["hits"]) for r in N.values()), differing=diff, max_separation_mas=max(sep), max_distance_change_au=float(np.abs(dd).max()))
print("control 2:", Z["same_matches"])
e, m, c = [sum(v) for v in zip(*[(r["expected"], r["matched"], r["covering"]) for r in N.values()])]; Z["calibration_25"] = dict(expected=e, matched=m, covering=c); print("matched against expected (flux times 0.75):", Z["calibration_25"])
H = json.load(open(hzf)); J = np.datetime64("1858-11-17T00:00:00"); K = {r["id"]: r for r in csv.DictReader(open(knf))}; Z["known"] = {}
for r in json.load(open(akn))["objects"]:
    q = dict(matched=r["matched"], covering=r["covering"], expected=r["expected"], verdict=r["verdict"], arc=r["arc"])
    if r["id"] in K:
        k = K[r["id"]]; t = float(k["mjd_utc"]); B, p = np.array(r["B"]), np.array(r["p"]); x, v = o.state(p, B); ob = R.roman([t])[0]; ours = float(np.linalg.norm(x[0] + v[0] * (t - o.T0) - ob)); true = float(k["orbit_distance_au"]); dec = 0.05; src = "published, one decimal"
        if k["name"] in H: true = float(np.interp(t, 61397 + 0.5 * np.arange(len(H[k["name"]]["rows"])), [float(z["delta"]) for z in H[k["name"]]["rows"]])); dec = 0.0; src = "JPL Horizons"
        d = max(0.0, abs(ours - true) - dec); q.update(name=k["name"], ours=ours, sig=r["sig"], sig_first=r["sig_first"], true=true, source=src, off=ours - true, sigma=d / r["sig"], percent=100 * d / true, passed=bool(d < 3 * r["sig"] and d < 0.02 * true))
    q["seen_ok"] = bool(r["expected"] < 3 or r["seen"]); Z["known"][r["id"]] = q; print(r["id"], {a: (round(b, 3) if isinstance(b, float) else b) for a, b in q.items()})
Z["passed"] = bool(not diff and all(q.get("passed", True) and q["seen_ok"] for q in Z["known"].values())); print("CONTROLS", "PASS" if Z["passed"] else "FAIL"); json.dump(Z, open(outf, "w"), indent=1)

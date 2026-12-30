"""A wrong orbit kept in a planted set: does it lie on ANOTHER planted object of the same set (all 40 are in the same images)? Planted data and geometry only; nothing about the target's own path.
usage: wrongplant.py <code dir> <data dir> <results dir> <id> <dm> <way>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1]); import orbit as o, grid
D, R, i, dm, way = Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6]
Rf = o.Ref(D / "ref"); q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == i); B = np.array(q["B"]); T = {}
for y in (2025, 2024):
    t = np.array(sorted(r["utc"] for r in json.load(open(D / f"plan{y}.json"))[i] if (D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz").exists())); ut = np.unique(t); T[y] = (ut, Rf.ctio(ut))
path = lambda p, y: o.path(np.array(p, float), B, *T[y], Rf)[0]
L = lambda n: json.load(open(R / f"{i}_{n}.json")); J, P = L(f"judge24_dm{dm}"), L(f"plant24_dm{dm}"); sh = {r["k"]: np.array(r["sh"]) for r in L(f"plant25_dm{dm}")["res"]}
tr = {y: {z["k"]: z for z in json.load(open(D / f"tr{y - 2000}_{i[-4:]}_{dm}.json"))} for y in (2025, 2024)}
for r, z in zip(J["res"], P["res"]):
    if way not in r["off"] or max(r["off"][way]) <= 2: continue
    k = r["kept"][way]; c = z["peaks"][k]; p, C = np.array(c["p"]), np.array(c["C"]); M, amp = grid.modes(p, C, B, *T[2024], Rf); act = [j for j in range(6) if 3 * amp[j] > .05] or [0]; f = p + M[:, act] @ np.array(c["d24"]["u"])
    print("planted object", r["k"], "shift", tr[2025][r["k"]]["shift"], "| wrong peak is number", k, "of 2025, score", round(c["score"], 2), "| its own planted peak: number", z["rank"], None if z["rank"] is None else ("2025 score %.2f, 2024 score %.2f" % (z["peaks"][z["rank"]]["score"], z["peaks"][z["rank"]]["d24"]["score"])), "| passing: registered", r["passed"]["shifts15"], "A17", r["passed"]["A17"]); print("  allowed in 2024 to move (3 sigma, arcsec)", c["d24"].get("region")); out = []
    for m in tr[2025]:
        e = {y: np.hypot(*(path(f, y) + sh[r["k"]] - path(tr[y][m]["p"], y) - tr[y][m]["shift"] * np.array(tr[y][m]["across"])).T) for y in T}; out.append((np.median(e[2024]), e[2024].min(), e[2024].max(), (e[2024] < 1.5).mean(), np.median(e[2025]), (e[2025] < 1.5).mean(), m, tr[2025][m]["shift"]))
    for v in sorted(out)[:4]: print("  planted object %d (shift %.0f): 2024 distance median %.2f, smallest %.2f, largest %.2f arcsec, exposures within 1.5 arcsec %.0f%% | 2025 median %.2f, within 1.5 arcsec %.0f%%" % (v[6], v[7], v[0], v[1], v[2], 100 * v[3], v[4], 100 * v[5]))

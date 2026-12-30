"""Planted sets: how far does the orbit after both seasons move IN 2025 from the orbit of the 2025 peak it started from? A large move means that the final orbit no longer passes through the 2025 signal. Planted data and geometry only.
usage: drift25.py <code dir> <data dir> <results dir> <id> <dm>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1]); import orbit as o, grid
D, R, i, dm = Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[5]
Rf = o.Ref(D / "ref"); q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == i); B = np.array(q["B"]); T = {}
for y in (2025, 2024):
    t = np.array(sorted(r["utc"] for r in json.load(open(D / f"plan{y}.json"))[i] if (D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz").exists())); ut = np.unique(t); T[y] = (ut, Rf.ctio(ut))
path = lambda p, y: o.path(np.array(p, float), B, *T[y], Rf)[0]; T25 = json.load(open(R / f"{i}_null25.json"))["T25"]
P = {r["k"]: r for r in json.load(open(R / f"{i}_plant24_dm{dm}.json"))["res"]}
for r in json.load(open(R / f"{i}_judge24_dm{dm}.json"))["res"]:
    for y in ("A17",):
        if y not in r["off"]: continue
        c = P[r["k"]]["peaks"][r["kept"][y]]; p, C = np.array(c["p"]), np.array(c["C"]); M, amp = grid.modes(p, C, B, *T[2024], Rf); act = [j for j in range(6) if 3 * amp[j] > .05] or [0]; u = np.array(c["d24"]["u"]); f = p + M[:, act] @ u
        e = np.hypot(*(path(f, 2025) - path(p, 2025)).T); s = np.sqrt((f - p) @ np.linalg.inv(C) @ (f - p))
        print(i, dm, "planted", r["k"], "right" if max(r["off"][y]) <= 2 else "WRONG", f"2025 score {c['score']:.2f} (T25 {T25:.2f}), move in 2025 median {np.median(e):.2f} largest {e.max():.2f} arcsec, {s:.1f} sigma from the 2025 orbit; region 2024", c["d24"]["region"][:2])

"""A wrong orbit kept in a planted set: is it the target itself? Geometry only: no image is read, no 2024 score is printed, the target's own 2024 path is not scored.
Compared on the sky (orbit + shift of the search): with the orbits of the target's own 2025 peaks (open25, committed) and with the shifted-search peaks of note A18.
usage: wrongwho.py <code dir> <data dir> <results dir> <id> <dm> <way>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1]); import orbit as o, grid
D, R, i, dm, way = Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6]
Rf = o.Ref(D / "ref"); q = next(z for z in json.load(open(D / "step1.json"))["objects"] if z["id"] == i); B = np.array(q["B"]); T = {}
for y in (2025, 2024):
    t = np.array(sorted(r["utc"] for r in json.load(open(D / f"plan{y}.json"))[i] if (D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz").exists())); ut = np.unique(t); T[y] = (ut, Rf.ctio(ut))
path = lambda p, y: o.path(np.array(p, float), B, *T[y], Rf)
def final(c):
    p, C = np.array(c["p"]), np.array(c["C"]); M, amp = grid.modes(p, C, B, *T[2024], Rf); act = [k for k in range(6) if 3 * amp[k] > .05] or [0]; return p + M[:, act] @ np.array(c["d24"]["u"])
L = lambda n: json.load(open(R / f"{i}_{n}.json"))
J, P, S = L(f"judge24_dm{dm}"), L(f"plant24_dm{dm}"), {r["k"]: r["sh"] for r in L(f"plant25_dm{dm}")["res"]}; tr = {z["k"]: z for z in json.load(open(D / f"tr25_{i[-4:]}_{dm}.json"))}; own = L("open25")["peaks"]
near = lambda a, b: np.hypot(*(a - b).T); rng = np.random.default_rng(1)
for r, z in zip(J["res"], P["res"]):
    if way not in r["off"] or max(r["off"][way]) <= 2: continue
    c = z["peaks"][r["kept"][way]]; sh = np.array(S[r["k"]]); f = final(c); X = {y: path(f, y)[0] for y in T}
    print(f"planted object k={r['k']} shift {tr[r['k']]['shift']:.0f} arcsec; planted one itself among the ten in 2025: {z['rank'] is not None}; check: distance from its orbit {near(X[2025], path(tr[r['k']]['p'], 2025)[0]).max():.2f} {near(X[2024], path(tr[r['k']]['p'], 2024)[0]).max():.2f}, stored {np.round(r['off'][way], 2).tolist()}")
    print(f"  wrong orbit: 2025 score {c['score']:.2f}; own best 2025 peak of {i}: {own[0]['score']:.2f}")
    for n, w in enumerate(own[:3]):
        e5 = near(X[2025] + sh, path(w["p"], 2025)[0]); A = path(np.array(w["p"]) + rng.multivariate_normal(np.zeros(6), np.array(w["C"]), 4000), 2024); e4 = near(X[2024] + sh, path(w["p"], 2024)[0]); m = np.hypot(*np.moveaxis(A - (X[2024] + sh), 2, 0)).max(1).min()
        print(f"  against own 2025 peak {n} (score {w['score']:.2f}): 2025 median {np.median(e5):.2f}, largest {e5.max():.2f} arcsec | 2024, orbit from 2025 only: median {np.median(e4):.2f}, largest {e4.max():.2f}; closest of 4000 orbits it allows: largest distance {m:.2f}")
    N = {round(x["shift"], 6): x["sh"] for s in ("null25", "null25_a17") for x in L(s)["res"]}; out = []
    for s in ("null24", "null24_a17"):
        for x in L(s)["res"]:
            for c2 in x["peaks"]:
                if c2["d24"]["score"] > 7.2: g = path(final(c2), 2024)[0] + np.array(N[round(x["shift"], 6)]); e = near(g, X[2024] + sh); e0 = near(g, path(own[0]["p"], 2024)[0]); out.append((x["shift"], np.median(e), e.max(), (e < 1.5).mean(), np.median(e0)))
    print("  shifted-search peaks above 7.2 in 2024 (A18), distance on the sky from the wrong orbit:")
    for v in sorted(out): print("    shift %.0f: median %.2f, largest %.2f arcsec, exposures within 1.5 arcsec %.0f%% | from own 2025 orbit carried to 2024: median %.2f" % (v[0], v[1], v[2], 100 * v[3], v[4]))

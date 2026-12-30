"""How bright are the linked targets compared with the planted objects? Amplitude 1 = the flux expected from the Roman F146 magnitude at the assumed colours. For planted objects (0.0 mag): every one whose own 2025 peak is among the ten, linked or not.
Also: move of the linked orbit in 2025 (as drift25.py) and the distance between linked targets on the sky in 2024 (are two of them the same object?).
usage: amp24.py <data dir> <results dir>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o, grid
D, R = Path(sys.argv[1]), Path(sys.argv[2]); Rf = o.Ref(D / "ref"); ids = json.load(open(R / "R1400-D014_limits.json"))["ids"]; Q = {z["id"]: z for z in json.load(open(D / "step1.json"))["objects"]}; sky = {}
def comb(c): a, b = c["d25"], c["d24"]; return (a["amp"] * a["info"] + b["amp"] * b["info"]) / (a["info"] + b["info"])
for i in ids:
    Z = json.load(open(R / f"{i}_open24.json")); k = Z["kept"]["A17"]; P = json.load(open(R / f"{i}_plant24_dm0.0.json"))["res"]; pa = [comb(r["peaks"][r["rank"]]) for r in P if r["rank"] is not None and r["peaks"][r["rank"]]["d24"].get("u") is not None]
    line = f"{i} F146 {Q[i]['mag146']:.2f} | planted amplitude median {np.median(pa) if pa else float('nan'):.2f} (n={len(pa)})"
    if k is not None:
        c = Z["peaks"][k]; B = np.array(Q[i]["B"]); T = {}
        for y in (2025, 2024):
            t = np.array(sorted(r["utc"] for r in json.load(open(D / f"plan{y}.json"))[i] if (D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz").exists())); ut = np.unique(t); T[y] = (ut, Rf.ctio(ut))
        p, C = np.array(c["p"]), np.array(c["C"]); M, amp = grid.modes(p, C, B, *T[2024], Rf); act = [j for j in range(6) if 3 * amp[j] > .05] or [0]; f = p + M[:, act] @ np.array(c["d24"]["u"]); e = np.hypot(*(o.path(f, B, *T[2025], Rf)[0] - o.path(p, B, *T[2025], Rf)[0]).T)
        ra, de = o.sky(o.path(f, B, *T[2024], Rf)[0], B); sky[i] = (T[2024][0], ra, de); line += f" | LINK amplitude {comb(c):.2f}, colour bands {[f+' %.1f' % ((c['d25']['bands'][f][0]+c['d24']['bands'][f][0])/np.sqrt(max(c['d25']['bands'][f][1]+c['d24']['bands'][f][1],1e-9))) for f in 'gri']}, move in 2025 median {np.median(e):.2f} largest {e.max():.2f} arcsec, region 2024 {c['d24']['region'][:2]}"
    print(line)
L = list(sky); near = []
for a in range(len(L)):
    for b in range(a):
        ta, ra, da = sky[L[a]]; tb, rb, db = sky[L[b]]; x = np.interp(ta, tb, rb); y = np.interp(ta, tb, db); w = (ta >= tb.min()) & (ta <= tb.max()); s = np.hypot((ra - x) * np.cos(np.radians(da)), da - y) * 3600; near.append((float(s[w].min()), L[a], L[b]))
print("closest pairs of links in 2024 (arcsec):", [(round(s), a[-4:], b[-4:]) for s, a, b in sorted(near)[:4]])

"""Test of known.py on made-up files in the Minor Planet Center's formats; no real file is read. Each target's own orbit is written at an old epoch in the MPCORB format, once exactly and once 5 arcmin away, and as tracklets of 2015, 2023 and 2025, among random
orbits and tracklets; a fast mover crosses each path. All must come back, the others not. usage: test_known.py <data dir> <results dir> <empty directory>"""
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import known as k, orbit as o
D, OUT, M = map(Path, sys.argv[1:4]); M.mkdir(parents=True, exist_ok=True); ids = [f.name[:10] for f in sorted(OUT.glob("*_final.json"))]; R = k.Long(); Q = k.targets(OUT, ids, R); rng = np.random.default_rng(1); EP = 60000.; day36 = "0123456789ABCDEFGHIJKLMNOPQRSTUV"
def elements(x, v):
    x, v = x @ k.ECL, v @ k.ECL; r = np.linalg.norm(x); h = np.cross(x, v); a = 1 / (2 / r - v @ v / o.K2); ev = np.cross(v, h) / o.K2 - x / r; e = np.linalg.norm(ev); i = np.arccos(h[2] / np.linalg.norm(h)); N = np.arctan2(h[0], -h[1]); n = np.array([np.cos(N), np.sin(N), 0]); m = np.cross(h / np.linalg.norm(h), n); w = np.arctan2(ev @ m, ev @ n); f = np.arctan2(x @ np.cross(h, ev) / np.linalg.norm(h) / e, x @ ev / e); E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2)); return np.degrees([(E - e * np.sin(E)) % (2 * np.pi), w % (2 * np.pi), N % (2 * np.pi), i]).tolist() + [e, a]
def line(el, name, ep="K232P", opp=3): M0, w, N, i, e, a = el; s = f"{'X0001':7s} {6.5:5.2f} {0.15:5.2f} {ep:5s} {M0:9.5f}  {w:9.5f}  {N:9.5f}  {i:9.5f}  {e:9.7f} {np.degrees(np.sqrt(o.K2 / a**3)):11.8f} {a:11.7f}  3 MPO000000    30   {opp} 2015-2023 0.20 M-v 3Ek MPCLINUX   0000"; return s.ljust(166) + name.ljust(28) + "20230225\n"
def back(q, dp=0.):
    p = q["p"] + np.array([dp, 0, 0, 0, 0, 0]); x, v = o.state(p, q["B"]); y, z, t = x, v, o.T0; n = int(np.ceil((o.T0 - EP) / 10)); h = (EP - o.T0) / n
    for _ in range(n): a = o.acc(y, t, R); b = o.acc(y + h / 2 * z, t + h / 2, R); c = o.acc(y + h / 2 * z + h * h / 4 * a, t + h / 2, R); d = o.acc(y + h * z + h * h / 2 * b, t + h, R); y, z, t = y + h * z + h * h / 6 * (a + b + c), z + h / 6 * (a + 2 * b + 2 * c + d), t + h
    return elements((y - R.f["sun"](EP))[0], (z - R.f["sun"].derivative()(EP))[0])
assert k.day(2023, 2, 25) == EP and day36[25] == "P"
rows = ["header\n", "-" * 160 + "\n"] + [line(back(q), "same " + i) for i, q in Q.items()] + [line(back(q, 300 / o.AS), "near " + i, opp=1) for i, q in Q.items()] + [line([*(rng.random(3) * 360), rng.random() * 30, rng.random() * .3, 2.2 + rng.random() * 45], "random") for _ in range(20000)]
gzip.open(M / "MPCORB.DAT.gz", "wt").writelines(rows); (M / "Distant.txt").write_text("".join(rows[2:2 + 2 * len(ids)]), newline="\n"); (M / "Unusual.txt").write_text("".join(rows[-50:]), newline="\n")
def obs(name, t, ra, de, code="W84"):
    from astropy.time import Time; c = Time(int(t), format="mjd").to_value("iso", subfmt="date").split("-"); a = ra % 360 / 15; s = "-" if de < 0 else "+"; d = abs(de); f = lambda x, w, n: "%02d %02d %0*.*f" % (int(x), int(x * 60 % 60), w, n, min(x * 3600 % 60, 60 - 10.0**-n)); return ("     " + name.ljust(7) + "  C" + f"{c[0]} {c[1]} {int(c[2]) + t % 1:08.5f} " + f(a, 6, 3) + s + f(d, 5, 2)).ljust(65) + "24.1 r" + " " * 6 + code + "\n"
L = []
for n, (i, q) in enumerate(Q.items()):
    for y, t0 in enumerate((57300.2, 60200.2, 60980.2)):
        for m in range(3): t = t0 + m / 24; L.append(obs(f"T{n:02d}{y}", t, float(q["ra"](t)) + 1e-3 * y, float(q["de"](t)))); L.append(obs(f"F{n:02d}{y}", t, float(q["ra"](t)) + (m - 1) * 5 / 3600, float(q["de"](t))))
for n in range(30000):
    t, a, d = 55000 + rng.random() * 6300, 25 + rng.random() * 25, -10 + rng.random() * 12
    for m in range(3): L.append(obs(f"R{n:05d}"[:7], t + m / 24, a + m * .01, d))
assert all(len(x) == 81 for x in L); gzip.open(M / "itf.txt.gz", "wt", newline="\n").writelines(L); (M / "SHA256.txt").write_text("".join(hashlib.sha256((M / f).read_bytes()).hexdigest() + " *" + f + "\n" for f in ("MPCORB.DAT.gz", "Distant.txt", "Unusual.txt", "itf.txt.gz")))
r = k.main(D, OUT, M, ids, gate=False); ok = True
for i in ids:
    for f in ("MPCORB.DAT.gz", "Distant.txt"): z = r["files"][f]["targets"][i]; ok &= [x["name"] for x in z if x["match"]] == ["same " + i] and any(x["name"] == "near " + i and 280 < x["arcsec"][-1] < 320 for x in z) and max(z[0]["arcsec"]) < 1
    z = r["files"]["itf.txt.gz"]["targets"][i]; want = {f"T{ids.index(i):02d}{y}   W84" for y, t in enumerate((57300, 60200, 60980)) if t > z["from_mjd"]}; got = {x["tracklet"] for x in z["match"]}; ok &= want <= got and not any(x.startswith("F") for x in got); print(i, "exact orbit", r["files"]["MPCORB.DAT.gz"]["targets"][i][0]["arcsec"], "tracklets", sorted(got), "3 sigma", r["three_sigma_on_dates"][i])
print("TEST", "PASSED" if ok else "FAILED")

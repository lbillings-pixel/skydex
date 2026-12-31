"""Our joint orbits against those of @guillochon's page four-distant-worlds-roman-1400-orbits (note A27).
usage: parent.py <data dir> <results dir> <directory with that page's orbits.csv, older_images.csv, new_images.csv, images_s140_s068_s117.csv, COMMIT.txt>   -> parent_compare.json"""
import sys, json, csv
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
D, OUT, PUB = map(Path, sys.argv[1:4]); R = o.Ref(D / "ref13"); T = lambda n: list(csv.DictReader(open(PUB / n, encoding="utf8"))); J = lambda n: json.loads((OUT / n).read_text("utf8"))
his = {"R1400-" + r["label"]: r for r in T("orbits.csv")}; old = T("older_images.csv"); new = T("new_images.csv") + T("images_s140_s068_s117.csv"); res = dict(commit=(PUB / "COMMIT.txt").read_text().strip(), page=sorted(his), objects={})
def carried(r):
    """that page's barycentric state (ICRS) at our epoch"""
    x, v = np.array([[float(r[k]) for k in ("x_au", "y_au", "z_au")]]), np.array([[float(r[k]) for k in ("vx_au_d", "vy_au_d", "vz_au_d")]]); t = float(r["epoch_jd_tdb"]) - 2400000.5; n = 40; h = (o.T0 - t) / n
    for _ in range(n):
        k1v = o.acc(x, t, R); k1x = v; k2v = o.acc(x + h / 2 * k1x, t + h / 2, R); k2x = v + h / 2 * k1v; k3v = o.acc(x + h / 2 * k2x, t + h / 2, R); k3x = v + h / 2 * k2v; k4v = o.acc(x + h * k3x, t + h, R); k4x = v + h * k3v
        x = x + h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); v = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v); t += h
    return x, v
def apart(p, ph, B, ut): q = o.path(np.array([p, ph]), B, ut, R.ctio(ut), R); return np.hypot(*(q[0] - q[1]).T)
for i in ("R1400-D021", "R1400-D030", "R1400-D031", "R1400-S117", "R1400-S140", "R1400-S084"):
    F = J(f"{i}_final.json"); p, C, B = (np.array(F[k]) for k in "pCB"); x, v = carried(his[i]); ph = o.params(x, v, B)[0]; d = ph - p; P = F["positions"]; ut = np.unique([r["mjd_utc"] for r in P]); s = apart(p, ph, B, ut)
    eo, eh = ({k: float(a[0]) for k, a in zip("aeiq", o.elements(z, B))} for z in (p, ph)); w = [r for r in old if r["object"] == i]; t = np.array([float(r["mjd_utc_mid"]) for r in w]); ob = R.ctio(t); assert 56300 < t.min() and t.max() < 61500  # the tables cover 2013 to June 2027; outside them the splines would extrapolate
    h = o.tan(np.array([float(r["ra_deg"]) for r in w]), np.array([float(r["dec_deg"]) for r in w]), B); e = np.hypot(*(h - o.path(p, B, t, ob, R)[0]).T); hh = np.hypot(*(h - o.path(ph, B, t, ob, R)[0]).T); K = o.jac(p, B, t, ob, R); sg = np.sqrt(np.einsum("tki,ij,tkj->tk", K, C, K)).max(1)
    m = {r["md5"] for r in P}; g = {r["archive_md5"] for r in new if r["object"] == i}; c = float(d @ np.linalg.solve(C, d))
    res["objects"][i] = dict(chi2=c, agree=c < 20.06, ours=eo, parent=eh, parent_p=ph.tolist(), arc_years=float(his[i]["arc_years"]), parent_page={k: float(his[i][n]) for k, n in zip("aeiq", ("a_bary_au", "e_bary", "i_bary_deg", "q_bary_au"))}, seasons=dict(exposures=len(ut), median=float(np.median(s)), max=float(s.max())),
        earlier=dict(images=len(w), first_mjd=float(t.min()), last_mjd=float(t.max()), median=float(np.median(e)), max=float(e.max()), our_sigma_median=float(np.median(sg)), our_sigma_max=float(sg.max()), sigmas_max=float((e / sg).max()), parent_orbit_max=float(hh.max())), shared=dict(ours=len(m), parent=len(g), both=len(m & g)))
    Q = J(f"{i}_open24.json"); K = {k for k in Q["kept"].values() if k is not None}; assert len(K) == 1; b = Q["peaks"][K.pop()]; res["objects"][i]["scores"] = dict(s25=b["d25"]["score"], s24=b["d24"]["score"])
i = "R1400-S068"; Z = J(f"{i}_open24.json"); x, v = carried(his[i]); rows = []; ut = np.unique([r["utc"] for y in (2024, 2025) for r in json.loads((D / f"plan{y}.json").read_text("utf8"))[i]]); B = np.array(next(z for z in json.loads((D / "step1.json").read_text("utf8"))["objects"] if z["id"] == i)["B"]); ph = o.params(x, v, B)[0]
for k, c in enumerate(Z["peaks"]): s = apart(np.array(c["p"]), ph, B, ut); rows.append(dict(rank=k, s25=c["d25"]["score"], nights25=c["d25"]["nights"], positive25=c["d25"]["positive"], s24=c["d24"]["score"], nights24=c["d24"]["nights"], positive24=c["d24"]["positive"], max=float(s.max()), median=float(np.median(s)), same=bool(s.max() <= 2)))
res["S068"] = dict(T25=Z["T25"], T24=Z["T24"], exposures=len(ut), paths=rows, parent={k: float(a[0]) for k, a in zip("aeiq", o.elements(ph, B))})
(OUT / "parent_compare.json").write_text(json.dumps(res, indent=0) + "\n", newline="\n"); print(json.dumps(res, indent=1))

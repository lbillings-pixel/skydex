"""Orbit of an accepted link: joint fit to the Roman positions and the DECam images of both seasons, and its predicted place in every DECam exposure that covers it.
usage: final.py <data dir> <results dir> <id>   -> <id>_final.json   (runs only if <id>_open24.json is committed and accepted)"""
import sys, json
from pathlib import Path
import numpy as np
a = sys.argv[1:]; sys.argv = ["link.py", a[0], a[1], "final", a[2]]; sys.path.insert(0, str(Path(__file__).parent)); import link, orbit as o
oid = a[2]; link.committed(link.name("open24")); Z = json.load(open(link.name("open24"))); assert Z["accepted"]; i = {Z["kept"]["A17"]} if "A17" in Z["kept"] else set(Z["kept"].values()); assert len(i) == 1 and None not in i; c = Z["peaks"][i.pop()]
def on(S, u):
    """keep only the detectors that the orbit crosses (less memory; the others hold nothing for it)"""
    P = np.einsum("nt,jtp->njp", S.feats(np.array([u], float)), S.pc)[0]; sh = next(m.shape for m in S.S if m is not None); k = (P[:, 0] > 2) & (P[:, 0] < sh[1] - 3) & (P[:, 1] > 2) & (P[:, 1] < sh[0] - 3); S.ok = S.ok & k; return S
A, B = link.season(2025, "red2025"), link.season(2024, "red2024")
B.refocus(c["p"], c["C"]); on(B, c["d24"]["u"]).load(); u, p, C, s = B.refine(c["d24"]["u"])  # prior: Roman and the 2025 images; data: the 2024 images
B.refocus(p, C); d24 = link.detail(B, np.zeros(len(B.act)), (0., 0.)); B.free(); A.refocus(p, C); on(A, np.zeros(len(A.act))).load(); d25 = link.detail(A, np.zeros(len(A.act)), (0., 0.)); A.free()
rows = []
for y, S in ((2024, B), (2025, A)):
    q = o.path(p, S.B, S.ut, S.ob, S.R)[0]; J = o.jac(p, S.B, S.ut, S.ob, S.R); e = np.sqrt(np.einsum("tki,ij,tkj->tk", J, C, J)); ra, de = o.sky(q, S.B)
    for j, r in enumerate(S.Z):
        if S.ok[j]: k = S.ui[j]; rows.append(dict(season=y, mjd_utc=r["utc"], filt=r["filt"], md5=r["md5"], hdu=r["hdu"], ra=round(float(ra[k]), 7), dec=round(float(de[k]), 7), sig_arcsec=[round(float(v), 4) for v in e[k]]))
X = np.random.default_rng(3).multivariate_normal(p, C, 4000); E = np.array(o.elements(X, A.B)); E0 = [float(v[0]) for v in o.elements(p, A.B)]; r0 = float(np.linalg.norm(o.state(p, A.B)[0]))
out = dict(id=oid, p=p.tolist(), C=C.tolist(), B=np.array(A.B).tolist(), epoch_mjd_tdb=o.T0, r_au=r0, elements={k: dict(value=E0[n], lo68=float(np.quantile(E[n], .16)), hi68=float(np.quantile(E[n], .84))) for n, k in enumerate(("a", "e", "i", "q"))}, roman_sigma=float(np.sqrt((p - link.p0) @ link.C0i @ (p - link.p0))), s2025={k: d25[k] for k in ("score", "nights", "positive", "amp")}, s2024={k: d24[k] for k in ("score", "nights", "positive", "amp")}, positions=rows)
link.save("final", out); print(oid, "r %.3f au" % r0, {k: (round(v["value"], 3), round(v["lo68"], 3), round(v["hi68"], 3)) for k, v in out["elements"].items()}, "roman %.2f sigma" % out["roman_sigma"], out["s2025"], out["s2024"], len(rows), "positions, largest 1-sigma error", max(max(r["sig_arcsec"]) for r in rows))

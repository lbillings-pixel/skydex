"""Which DECam detectors to read, from positions and archive metadata only (no pixels).
usage: plan.py <loop/tools> <ref dir> <step1.json> <decam.json> <season 2025|2024> <raw dir> <out.json>"""
import json, sys, datetime as dt
from pathlib import Path
import numpy as np
sys.path[:0] = [sys.argv[1], str(Path(__file__).parent)]; import fetch, orbit as o, grid
R = o.Ref(sys.argv[2]); S = json.load(open(sys.argv[3]))["objects"]; D = json.load(open(sys.argv[4])); D = D[1:] if isinstance(D, list) else D; Y = int(sys.argv[5]); raw = Path(sys.argv[6]); raw.mkdir(parents=True, exist_ok=True)
mjd = lambda s: (np.datetime64(s.replace("Z", "")[:23], "ms") - np.datetime64("1858-11-17T00:00:00", "ms")).astype(float) / 86400000.0
U = "https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=hdu&limit=60000"; lo, hi = f"{Y}-06-01", f"{Y+1}-02-28"
meta = {}
for r in D:
    if lo <= r["dateobs_center"][:10] <= hi and (r["release_date"] or "9")[:10] <= "2026-12-27" and r["ifilter"][0] in "gri" and (r["exposure"] or 0) >= 30: meta[r["md5sum"]] = r
out = {}
for q in S:
    B = np.array(q["B"]); p, C = np.array(q["p"]), np.array(q["cov"]); td = np.arange(mjd(lo), mjd(hi), 5.0); n = o.path(p, B, td, R.ctio(td), R)[0]
    ra, de = o.sky(n, B); f = raw / f"{q['id']}_{Y}.json"
    if not f.exists():
        body = {"outfields": ["md5sum", "hdu:hdu_idx", "hdu:ra_center", "hdu:dec_center", "hdu:ra_min", "hdu:ra_max", "hdu:dec_min", "hdu:dec_max", "hdu:FWHM"], "search": [["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"], ["dateobs_center", lo, hi],
                ["hdu:ra_center", float(ra.min() - .25), float(ra.max() + .25)], ["hdu:dec_center", float(de.min() - .2), float(de.max() + .2)]]}
        f.write_bytes(fetch.get(U, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"}, timeout=600))
    H = [h for h in json.load(open(f))[1:] if (h.get("md5sum") or h.get("file:md5sum")) in meta]; assert len(H) < 59000
    best = {}  # one version per exposure: the latest file name version
    for h in H: m = meta[h.get("md5sum") or h["file:md5sum"]]; k = (m["dateobs_center"][:19], m["ifilter"][0]); v = m["archive_filename"].split("/")[-1]; best[k] = max(best.get(k, ("", "")), (v, m["md5sum"]))
    keep = {v[1] for v in best.values()}; H = [h for h in H if (h.get("md5sum") or h["file:md5sum"]) in keep]
    if not H: out[q["id"]] = []; print(q["id"], "no detectors"); continue
    t = np.array([mjd(meta[h.get("md5sum") or h["file:md5sum"]]["dateobs_center"]) for h in H]); ut, inv = np.unique(t, return_inverse=True); ob = R.ctio(ut); M, amp = grid.modes(p, C, B, ut, ob, R)
    rng = np.random.default_rng(3); L = np.linalg.cholesky(C); P = [p]  # A3: 400 random allowed orbits
    while len(P) < 401:
        e = rng.normal(size=6)
        if e @ e < 9 and o.energy(p + L @ e, B, R)[0] < 0: P.append(p + L @ e)
    P = np.array(P); W = o.path(P, B, ut, ob, R); rows = []
    for h, j in zip(H, inv):
        ra, de = o.sky(W[:, j], B); g = lambda k: float(h["hdu:" + k]); ins = (ra > g("ra_min") + .004) & (ra < g("ra_max") - .004) & (de > g("dec_min") + .004) & (de < g("dec_max") - .004)
        if ins[0] or ins.mean() >= .02: m = meta[h.get("md5sum") or h["file:md5sum"]]; rows.append(dict(md5=m["md5sum"], hdu=int(g("hdu_idx")) + 1, ra0=g("ra_center"), de0=g("dec_center"),  # the archive counts detectors from 0, the file has the primary header at 0
                                              utc=float(ut[j]), filt=m["ifilter"][0], exp=m["exposure"], fwhm=h["hdu:FWHM"], frac=float(ins.mean()), name=m["archive_filename"].split("/")[-1]))
    out[q["id"]] = rows; X = {r["md5"] for r in rows}; P, amp, num = grid.allowed(p, C, B, ut, ob, R, cap=3e8) if len(ut) > 5 else (None, amp, None)
    print(q["id"], q["mag"], "exposures", len(X), "detectors", len(rows), "nights", len({int(r["utc"] - .2) for r in rows}), "bands", {b: len({r["md5"] for r in rows if r["filt"] == b}) for b in "gri"}, "hours %.1f" % (sum({r["md5"]: r["exp"] for r in rows}.values()) / 3600), "3-sigma arcsec", np.round(3 * amp, 1).tolist(), "orbits", None if P is None else len(P), num, flush=True)
json.dump(out, open(sys.argv[7], "w")); A = {(r["md5"], r["hdu"]) for v in out.values() for r in v}; print("different detectors", len(A), "GB at 5.2 MB each", round(len(A) * 5.2e-3, 1))

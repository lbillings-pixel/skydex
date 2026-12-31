"""The search turned round (note A28, after the results): 2024 images first, from the Roman positions alone; is the same orbit the best, and does it then predict 2025?
usage: reversed.py <data dir> <results dir> <id>   -> <id>_reversed.json   (method and first run: the red team of 30 December)"""
import json, sys
from pathlib import Path
import numpy as np
D, OUT, oid = sys.argv[1:4]; sys.path.insert(0, str(Path(__file__).parent)); sys.argv = ["link.py", D, OUT, "reversed", oid]
import link, orbit as o
F = json.load(open(link.name("final"))); pj = np.array(F["p"]); far = lambda p, S: float(np.hypot(*(o.path(np.array(p), S.B, S.ut, S.ob, S.R)[0] - o.path(pj, S.B, S.ut, S.ob, S.R)[0]).T).max())
B = link.season(2024, "red2024"); B.load(); U = B.grid(); own = link.distinct(B, U, (0., 0.), n=5); peaks = [dict(score=c["score"], from_joint_orbit=far(c["p"], B)) for c in own]; v = np.linspace(60, 300, 20); null = []
for s in np.r_[v, -v]: sh = (B.across * s).tolist(); null.append(dict(shift=float(s), score=max(B.refine(u, sh)[3] for _, u in B.peaks(U, B.score(U, sh), n=3))))
B.free(); del B; A = link.season(2025, "red2025"); A.load(); c = own[0]; a = link.look24(A, c, (0., 0.)); f = A.p + A.M[:, A.act] @ np.array(a["u"]); w = np.linspace(40, 300, 20); n25 = [dict(shift=float(s), score=link.look24(A, c, (A.across * s).tolist())["score"]) for s in np.r_[w, -w]]
r = dict(id=oid, orbits_tried=len(U), peaks2024=peaks, shifted2024=null, s2025=dict(score=a["score"], nights=a["nights"], positive=a["positive"], from_joint_orbit=far(f, A)), shifted2025=n25); link.save("reversed", r)
print(oid, "2024 first: best %.2f, %.2f arcsec from the joint orbit; highest of %d shifted %.2f; then 2025: %.2f, %.2f arcsec; highest of %d shifted %.2f" % (peaks[0]["score"], peaks[0]["from_joint_orbit"], len(null), max(x["score"] for x in null), a["score"], r["s2025"]["from_joint_orbit"], len(n25), max(x["score"] for x in n25)))

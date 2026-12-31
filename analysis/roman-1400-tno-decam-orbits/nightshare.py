"""Note A29: what one night adds to the score of a joint orbit (S140: asteroid 1997 TM lay 7 arcsec from its place on 20 November 2024). The night's own score, and the season's score with and without it, from the stored maps with our limits per exposure (4) and per night (5).
usage: nightshare.py <data dir> <results dir> <id> <season> <night>   -> nightshare.json"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import reviewer_tools as rt
D, R, oid, y, night = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); E = rt.Eph(D / "ref"); F = json.load(open(R / f"{oid}_final.json")); M = rt.Maps(D, oid, y)
ut, ui = np.unique(M.utc, return_inverse=True); ra, de = rt.orbit(E, *rt.state(F["p"], F["B"]), rt.T0, ut, E.ctio(ut)); ra, de = ra[ui], de[ui]
v = np.array([rt.bil(M.b[M.at[j]], *rt.pix(M.rows[j]["c0"], M.rows[j]["cf"], ra[j], de[j])) if M.ok[j] and M.at[j] is not None else np.nan for j in range(len(ra))]); k = np.isfinite(v); n, s, a, t = M.night[k], v[k], M.a[k], M.utc[k]
Z = {}
for q in np.unique(n): m = n == q; b = (a[m] ** 2).sum(); Z[int(q)] = (float(np.clip((np.clip(s[m], -4, 4) * a[m]).sum() / np.sqrt(b), -5, 5)), float(b))
total = lambda skip: sum(z * b ** .5 for q, (z, b) in Z.items() if q != skip) / sum(b for q, (z, b) in Z.items() if q != skip) ** .5
r = dict(id=oid, season=y, night=night, exposures=[[round(float(u), 5), round(float(x), 2)] for u, x in zip(t[n == night], s[n == night])], night_score=Z[night][0], score=total(None), score_without=total(night), nights=len(Z), committed_score=F[f"s{y}"]["score"])
(R / "nightshare.json").write_text(json.dumps(r, indent=1) + "\n", "utf8", newline="\n"); print(r)

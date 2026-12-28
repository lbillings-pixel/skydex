"""How much a brighter neighbour really costs (after the opening, prompted by the second independent review; no verdict changes). For every miss of a 'not confirmed' object beside a source at least 3 mag brighter: the density of catalogue sources of the
object's magnitude at that distance from sources of the neighbour's magnitude, over the density 3 to 5 arcsec from the same sources, in all cut-outs of that pass and filter. The chance to detect the object is multiplied by this share.
usage: after4.py <ref> <objects> <detections> <plan> <cuts> <arcs_178.json> <after2.json> <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
ref, objf, detf, planf, cutf, arcf, a2f, outf = sys.argv[1:]; sys.argv = ["arcs.py", ref, objf, detf, planf, cutf, "1", "x", "x"]
sys.path.insert(0, str(Path(__file__).parent)); import arcs as a
a.load(); A = {r["id"]: r for r in json.load(open(arcf))["objects"]}; NX = json.load(open(a2f))["next_to"]; res = {}; SKY = {}
for i in A:
    for e, t, xy, c in a.local(i)[1]:
        if t is not None: k = c[:, 0] >= 4 * c[:, 1]; SKY.setdefault(e["epoch"], []).append((e["file"], xy[k], a.ZP(c[k, 0]), xy, a.ZP(c[:, 0])))
def share(epoch, near, faint, r):
    """sources within 0.4 mag of faint at r (0.25 arcsec to each side) from sources within 0.4 mag of near: count over the number expected from 3 to 5 arcsec"""
    n = ref_ = pairs = 0; lo, hi = max(r - .25, 0), r + .25; seen = set()
    for f, xf, mf, xb, mb in SKY.get(epoch, []):
        F, B = xf[abs(mf - faint) < .4], xb[abs(mb - near) < .4]; B = np.array([b for b in B if (f, *np.round(b, 1)) not in seen]).reshape(-1, 2); seen |= {(f, *np.round(b, 1)) for b in B}
        if len(F) and len(B): b0, b1 = xb.min(0) + 5, xb.max(0) - 5; B = B[((B > b0) & (B < b1)).all(1)]
        if not len(F) or not len(B): continue
        d = cKDTree(F).sparse_distance_matrix(cKDTree(B), 5.0, output_type="coo_matrix").data; n += int(((d > lo) & (d < hi) & (d > 1e-6)).sum()); ref_ += int((d > 3).sum()); pairs += len(B)
    want = ref_ * (hi**2 - lo**2) / 16; return dict(share=round(min(n / want, 1.0), 2) if want > 0 else None, found=n, expected=round(want, 1), neighbours=pairs)
for i, q in NX.items():
    r = A[i]; hits = [h for h in r["hits"]]; ch, fa, rows = [], [], []
    for x in q["list"]:
        s = share(x["epoch"], x["bright"][1], r["mag"], x["bright"][0]) if x["bright"] else None; ch.append(x["chance"]); fa.append(s["share"] if s else 1.0); rows.append(dict(epoch=x["epoch"], chance=x["chance"], neighbour=x["bright"], **(s or {})))
    ch, fa = np.array(ch), np.array(fa, float); res[i] = dict(matched=r["matched"], misses=len(ch), expected_among_misses=round(float(ch.sum()), 2), expected_with_neighbours=round(float((ch * fa).sum()), 2), chance_no_detection_at_these=float(np.prod(1 - ch * fa)), list=rows)
    print(i, {k: v for k, v in res[i].items() if k != "list"}, [(x["neighbour"], x["share"], x["found"], x["expected"]) for x in rows if x["neighbour"]])
json.dump(res, open(outf, "w"), indent=1)

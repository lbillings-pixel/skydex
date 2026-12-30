"""2023: add, from the same exposures, the detectors that can serve as sky for the templates (same limits as search.py: centre within 0.28 deg in RA and 0.14 deg in Dec of a detector the object is on).
usage: sky23.py <plan2023.json> <raw hdu dir> <out plan with sky detectors> <id> [...]"""
import json, sys
P = json.load(open(sys.argv[1])); out = {}
for i in sys.argv[4:]:
    own = P[i]; M = {r["md5"]: r for r in own}; have = {(r["md5"], r["hdu"]) for r in own}; rows = [dict(r, own=True) for r in own]
    for h in json.load(open(f"{sys.argv[2]}/{i}_2023.json"))[1:]:
        m = h.get("md5sum") or h["file:md5sum"]; k = (m, int(float(h["hdu:hdu_idx"])) + 1)
        if m not in M or k in have: continue
        a, d = float(h["hdu:ra_center"]), float(h["hdu:dec_center"])
        if any(M[m]["filt"] == r["filt"] and abs(a - r["ra0"]) < .28 and abs(d - r["de0"]) < .14 for r in own): have.add(k); rows.append(dict(M[m], hdu=k[1], ra0=a, de0=d, fwhm=h["hdu:FWHM"], own=False))
    out[i] = rows; print(i, "own detectors", len(own), "sky detectors", len(rows) - len(own), "exposures", len(M))
A = {(r["md5"], r["hdu"]) for v in out.values() for r in v}; print("different detectors", len(A), "in", len({a for a, _ in A}), "exposures, GB at 5.2 MB each", round(len(A) * 5.2e-3, 1)); json.dump(out, open(sys.argv[3], "w"))

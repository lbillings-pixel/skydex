"""Prior-claim check, part 2 (SIMBAD, CfA mirror): for every candidate, the SIMBAD object at the DR4 position propagated
to J2000 (10 arcsec, nearest), its type and identifiers, SIMBAD objects within 30 arcsec, and its references whose
title or abstract mention multiplicity keywords. Writes lit/simbad_status.csv and lit/simbad_refs.csv."""
import re, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "lit")
from simbad import sq

KW = re.compile(r"binar|companion|multiplicit|orbit|astrometric|brown dwarf|planet|speckle|adaptive optics|"
                r"resolved|double|triple|radial.velocit|acceleration|wobble|perturbation|unseen", re.I)
s = pd.read_csv("lit/dr3_status.csv", dtype={"source_id": "int64"})
st, refs = [], []
for r in s.itertuples():
    dt = 2000.0 - r.ref_epoch
    pm = np.nan_to_num([r.pmra4, r.pmdec4])
    ra = r.ra4 + dt * pm[0] / 3.6e6 / np.cos(np.radians(r.dec4)); de = r.dec4 + dt * pm[1] / 3.6e6
    near = sq(f"SELECT oid, main_id, otype, sp_type, nbref, DISTANCE(POINT('ICRS',{ra},{de}), POINT('ICRS',ra,dec))*3600 AS sep "
              f"FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{de},{30/3600})) ORDER BY sep")
    if not near or float(near[0]["sep"]) > 10:
        st.append(dict(source_id=r.source_id, name=r.name, cls=r.cls, simbad_id=None)); continue
    o = near[0]
    ids = sq(f"SELECT ids FROM ids WHERE oidref={o['oid']}")
    rr = sq(f"SELECT bibcode, \"year\", title, abstract, nbobject FROM has_ref JOIN ref ON oidbibref=oidbib "
            f"WHERE oidref={o['oid']}")
    hits = [x for x in rr if KW.search((x["title"] or "") + " " + (x["abstract"] or ""))]
    for x in hits:
        refs.append(dict(source_id=r.source_id, name=r.name, cls=r.cls, bibcode=x["bibcode"], year=x["year"],
                         nbobject=x["nbobject"], title=x["title"], kw=",".join(sorted(set(m.lower() for m in KW.findall(
                             (x["title"] or "") + " " + (x["abstract"] or "")))))))
    st.append(dict(source_id=r.source_id, name=r.name, cls=r.cls, simbad_id=o["main_id"], otype=o["otype"],
                   sp_type=o["sp_type"], sep=float(o["sep"]), nbref=int(o["nbref"] or 0), n_kw_refs=len(hits),
                   n_kw_refs_small=sum(int(x["nbobject"] or 999) <= 50 for x in hits),
                   neighbours=";".join(f"{x['main_id']}({x['otype']},{float(x['sep']):.1f})" for x in near[1:6]),
                   ids=ids[0]["ids"] if ids else ""))
    time.sleep(0.3)
pd.DataFrame(st).to_csv("lit/simbad_status.csv", index=False)
pd.DataFrame(refs).to_csv("lit/simbad_refs.csv", index=False)
print("done", len(st), "refs", len(refs))

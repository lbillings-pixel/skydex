"""Part 1b: DR4 positions for all candidates; for those whose DR4 source_id is not in DR3, a positional DR3 match
(10 arcsec, propagated with the DR4 proper motion to 2016.0; nearest within 1 mag in G)."""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, ".")
from taphelp import q

s = pd.read_csv("lit/dr3_status.csv", dtype={"source_id": "int64"})
ids = ",".join(str(x) for x in s.source_id)
p4 = pd.DataFrame(q(f"SELECT source_id, ra AS ra4, dec AS dec4, pmra AS pmra4, pmdec AS pmdec4, phot_g_mean_mag AS g4, ref_epoch "
                    f"FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"))
p4 = p4.apply(pd.to_numeric)
p4["source_id"] = p4.source_id.astype("int64")
s = s.merge(p4, on="source_id", how="left")
rows = []
for r in s[s.ra.isna()].itertuples():
    dt = 2016.0 - r.ref_epoch
    pm = np.nan_to_num([r.pmra4, r.pmdec4])
    ra = r.ra4 + dt * pm[0] / 3.6e6 / np.cos(np.radians(r.dec4)); de = r.dec4 + dt * pm[1] / 3.6e6
    m = q(f"SELECT source_id, ra, dec, ruwe, phot_g_mean_mag, non_single_star, DISTANCE(POINT({ra},{de}), POINT(ra,dec))*3600 AS sep "
          f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{de},{10/3600})) ORDER BY sep")
    m = [x for x in m if abs(float(x["phot_g_mean_mag"] or 99) - r.g4) < 1]
    rows.append(dict(source_id=r.source_id, name=r.name, dr3_match=m[0]["source_id"] if m else None,
                     dr3_sep=float(m[0]["sep"]) if m else np.nan, dr3_ruwe_x=m[0]["ruwe"] if m else None,
                     dr3_nss_flag_x=m[0]["non_single_star"] if m else None, n_dr3_within10=len(m)))
x = pd.DataFrame(rows)
s = s.merge(x[["source_id", "dr3_match", "dr3_sep", "dr3_ruwe_x", "dr3_nss_flag_x", "n_dr3_within10"]], on="source_id", how="left")
s.to_csv("lit/dr3_status.csv", index=False)
pd.set_option("display.width", 250)
print(x.to_string())

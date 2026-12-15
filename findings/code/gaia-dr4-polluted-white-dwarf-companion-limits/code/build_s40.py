"""S40: O'Brien+2024 40 pc white dwarfs -> DR4 source_id (dr3_neighbourhood, probable_match), DR4 astrometry and
photometry, NSS solutions and exoplanet-candidate flags. Inputs read as data only."""
import os
import sys

import numpy as np
import pandas as pd

import tap

OB = "raw/catalogs/obrien2024_40pc/TableA1_full_sample.csv"
ob = pd.read_csv(OB, dtype={"DR3_source_id": "int64"})
os.makedirs("raw/s40", exist_ok=True)


def batched(ids, q, tag, n=200):
    parts = []
    for k in range(0, len(ids), n):
        out = f"raw/s40/{tag}_{k:05d}.csv"
        if not os.path.exists(out):
            tap.sync(q.format(ids=",".join(map(str, ids[k:k + n]))), out)
        parts.append(pd.read_csv(out, dtype={"source_id": "int64", "dr3_source_id": "int64"}))
    return pd.concat(parts, ignore_index=True)


m = batched(list(ob.DR3_source_id),
            "SELECT source_id, dr3_source_id, magnitude_difference, angular_distance, probable_match "
            "FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})", "dr3n")
print("neighbourhood rows", len(m), "probable_match values", m.probable_match.value_counts().to_dict())
pm = m[m.probable_match.astype(str).str.lower() == "true"]
multi = pm.groupby("dr3_source_id").size()
print("DR3 ids with >1 probable DR4 match:", int((multi > 1).sum()))
# one DR4 id per DR3 id: smallest angular distance among probable matches
pm = pm.sort_values("angular_distance").drop_duplicates("dr3_source_id")
unmatched = ob[~ob.DR3_source_id.isin(pm.dr3_source_id)]
unmatched.to_csv("data/s40_unmatched.csv", index=False)
print("unmatched:", len(unmatched))
# inner join keeps source_id int64 (a left join turned it into float64 and corrupted 64-bit ids; amendment 2)
s = ob.merge(pm[["dr3_source_id", "source_id", "angular_distance", "magnitude_difference"]],
             left_on="DR3_source_id", right_on="dr3_source_id", how="inner")
assert s.source_id.dtype == "int64"
ids = list(s.source_id)
g = batched(ids, "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, "
                 "astrometric_excess_noise, astrometric_n_good_obs_al, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude "
                 "FROM gaiadr4.gaia_source WHERE source_id IN ({ids})", "gs")
s = s.merge(g, on="source_id", how="left", suffixes=("_dr3", ""))
nss = []
for t in ("nss_two_body_orbit", "nss_acceleration_astro", "nss_two_body_orbit_supp", "nss_acceleration_astro_supp",
          "nss_non_linear_spectro", "nss_vim_fl", "nss_resolved_pair", "nss_multiple_orbits"):
    x = batched(ids, f"SELECT source_id, solution_type FROM gaiadr4.{t} WHERE source_id IN ({{ids}})", f"nss_{t}")
    x["table"] = t
    nss.append(x)
nss = pd.concat(nss, ignore_index=True)
nss.to_csv("data/s40_nss.csv", index=False)
ex = batched(ids, "SELECT * FROM gaiadr4.gaia_exoplanet_candidates WHERE source_id IN ({ids})", "exo")
ex.to_csv("data/s40_exocand.csv", index=False)
s["nss_types"] = s.source_id.map(nss.groupby("source_id").apply(lambda x: ";".join(sorted(set(x.table + ":" + x.solution_type)))))
s["exo_cand"] = s.source_id.isin(ex.source_id)
s["polluted"] = s.SpT.astype(str).str.contains("Z")
s.to_csv("data/s40.csv", index=False)
print("S40 rows", len(s), "polluted", int(s.polluted.sum()), "with any NSS", int(s.nss_types.notna().sum()),
      "exo candidates", int(s.exo_cand.sum()))
print(s.phot_g_mean_mag.describe())

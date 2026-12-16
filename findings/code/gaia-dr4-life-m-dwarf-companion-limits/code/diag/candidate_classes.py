"""Sort vetted non-NSS detections into classes (descriptive; not a vetting rule). Both K2b variants:
'written' (amendment 5, formal covariances: K2b_p_formal) and 'scaled' (amendment 6, adopted: K2b_p)."""
import re
import numpy as np, pandas as pd

v = pd.read_csv("out/vetting_b.csv", dtype={"source_id": "int64"})
tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"})[["source_id", "dist_st_value"]]
v = v.merge(tg, on="source_id", how="left")
base = v.K2a_pass & v.K3_pass & (v.K6 != "FAIL")
v["vet_written"] = base & (v.K2b_p_formal.isna() | (v.K2b_p_formal > 0.0027))
v["vet_scaled"] = base & (v.K2b_p.isna() | (v.K2b_p > 0.0027))
stem = lambda s: re.sub(r"\s*[AB]$", "", re.sub(r"\s+", " ", s.strip()))
v["stem"] = v.name.map(stem)
c = v[v.nss_types.isna() & (v.vet_written | v.vet_scaled)].copy()
pair = c.stem.map(c.stem.value_counts()) > 1
edge = (c.e >= 0.949) | (c.P > 2900) | c.m_comp_MJ.isna()
flag = c.binary_flag.fillna(False).astype(bool) | c.blend_flag.fillna(False).astype(bool)
c["cls"] = np.select([c.in_nsd.astype(bool), pair, flag, edge],
                     ["in_NSD", "both_components", "flagged_binary_or_blend", "unconstrained_fit"], "clean")
c["plx_vs_life"] = c.dist_pc / c.dist_st_value
c.to_csv("out/candidates_b.csv", index=False)
for k in ("vet_written", "vet_scaled"):
    print(k, int(c[k].sum()), c[c[k]].cls.value_counts().to_dict())
pd.set_option("display.width", 250)
print(c[c.cls == "clean"][["name", "n", "kind", "S", "T", "P", "e", "m_comp_MJ", "K6", "ruwe", "dist_st_value", "plx_vs_life",
                           "vet_written", "vet_scaled"]].round(2).to_string())

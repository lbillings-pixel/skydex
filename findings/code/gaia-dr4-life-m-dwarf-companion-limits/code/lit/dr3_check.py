"""Prior-claim check, part 1: Gaia DR3 status of the vetted non-NSS candidates (out/candidates_b.csv):
DR3 RUWE, DR3 NSS solutions (two-body orbit, acceleration, non-linear spectro, VIM), positions for later lookups."""
import sys
import pandas as pd
sys.path.insert(0, ".")
from taphelp import q

c = pd.read_csv("out/candidates_b.csv", dtype={"source_id": "int64"})
ids = ",".join(str(x) for x in c.source_id)
src = pd.DataFrame(q(f"SELECT source_id, ra, dec, ruwe AS ruwe_dr3, phot_g_mean_mag AS g_dr3, parallax AS plx_dr3, "
                     f"radial_velocity AS rv_dr3, non_single_star FROM gaiadr3.gaia_source WHERE source_id IN ({ids})"))
tabs = {"orbit": "nss_two_body_orbit", "accel": "nss_acceleration_astro", "nlspec": "nss_non_linear_spectro", "vim": "nss_vim_fl"}
nss = []
for k, t in tabs.items():
    cols = "source_id, nss_solution_type" + (", period, eccentricity, significance" if k == "orbit" else "")
    for r in q(f"SELECT {cols} FROM gaiadr3.{t} WHERE source_id IN ({ids})"):
        nss.append(dict(r, table=k))
nss = pd.DataFrame(nss)
if len(nss):
    nss["source_id"] = nss.source_id.astype("int64")
    agg = nss.groupby("source_id").agg(dr3_nss=("nss_solution_type", lambda s: ";".join(s)),
                                       dr3_P=("period", "first") if "period" in nss else ("table", "first"))
else:
    agg = pd.DataFrame(columns=["dr3_nss", "dr3_P"])
src["source_id"] = src.source_id.astype("int64")
out = c[["source_id", "name", "cls", "vet_written", "vet_scaled", "P", "e", "m_comp_MJ", "dist_st_value", "dist_pc"]] \
    .merge(src, on="source_id", how="left").merge(agg, left_on="source_id", right_index=True, how="left")
out.to_csv("lit/dr3_status.csv", index=False)
print(len(out), "in DR3 gaia_source:", int(out.ra.notna().sum()), "with DR3 NSS:", int(out.dr3_nss.notna().sum()))
print(out.groupby("cls").apply(lambda g: f"{len(g)} stars, DR3 NSS {g.dr3_nss.notna().sum()}").to_string())
pd.set_option("display.width", 250)
f = out[out.cls.isin(["clean", "unconstrained_fit"])]
print(f[["name", "cls", "P", "e", "m_comp_MJ", "ruwe_dr3", "non_single_star", "dr3_nss", "dr3_P", "ra", "dec"]].to_string())

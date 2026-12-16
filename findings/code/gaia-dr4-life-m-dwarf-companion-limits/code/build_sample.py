"""Targets (prereg 'Sample'): LIFE M dwarfs <= 20 pc, G 6-16, with Gaia DR3 id -> DR4 source, NSS rows, blend flag.
Writes data/life_raw.csv, data/targets.csv, data/nss.csv."""
import csv
import io
import os
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

from taphelp import q

os.makedirs("data", exist_ok=True)


def gavo(adql):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql,
                                "MAXREC": "200000"}).encode()
    r = urllib.request.Request("https://dc.g-vo.org/tap/sync", d, {"User-Agent": "skydex-analysis"})
    return pd.DataFrame(list(csv.DictReader(io.StringIO(urllib.request.urlopen(r, timeout=300).read().decode()))))


if not os.path.exists("data/life_raw.csv"):
    L = gavo("SELECT s.object_idref, o.main_id, s.dist_st_value, s.mag_g_value, s.mass_st_value, s.sptype_string, "
             "s.binary_flag, i.id AS gaia_dr3 FROM life_td.star_basic AS s JOIN life_td.object AS o "
             "ON s.object_idref=o.object_id JOIN life_td.ident AS i ON s.object_idref=i.object_idref "
             "WHERE s.class_temp='M' AND s.dist_st_value<=20 AND s.mag_g_value BETWEEN 6 AND 16 "
             "AND i.id LIKE 'Gaia DR3 %'")
    L.to_csv("data/life_raw.csv", index=False)
L = pd.read_csv("data/life_raw.csv")
L["dr3_id"] = L.gaia_dr3.str.replace("Gaia DR3 ", "").astype("int64")
L = L.drop_duplicates("object_idref")
print("LIFE M <= 20 pc, G 6-16, with DR3 id:", len(L))


def chunks(ids, n=400):
    ids = list(ids)
    for i in range(0, len(ids), n):
        yield ",".join(str(x) for x in ids[i:i + n])


COLS = "source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe"
g = pd.concat([pd.DataFrame(q(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({c})"))
               for c in chunks(L.dr3_id)])
# ids stay Python ints throughout: a float column (from NaN in a left merge) corrupts 19-digit source_ids
g["source_id"] = g.source_id.map(int)
dr4_of = {i: i for i in g.source_id}  # same source_id in DR4
miss = [i for i in L.dr3_id.map(int) if i not in dr4_of]
if miss:
    nb = pd.concat([pd.DataFrame(q(f"SELECT dr3_source_id, source_id AS dr4_source_id, angular_distance, probable_match "
                                   f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({c})")) for c in chunks(miss)])
    nb = nb[nb.probable_match.str.lower() == "true"].copy()
    nb["angular_distance"] = pd.to_numeric(nb.angular_distance)
    nb = nb.sort_values("angular_distance").drop_duplicates("dr3_source_id")
    print("DR3 ids not in DR4:", len(miss), "; probable matches:", len(nb))
    for r in nb.itertuples():
        dr4_of[int(r.dr3_source_id)] = int(r.dr4_source_id)
    new = [v for k, v in dr4_of.items() if k != v]
    if new:
        g2 = pd.concat([pd.DataFrame(q(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({c})"))
                        for c in chunks(new)])
        g2["source_id"] = g2.source_id.map(int)
        g = pd.concat([g, g2]).drop_duplicates("source_id")
L["source_id"] = pd.Series([dr4_of.get(int(i)) for i in L.dr3_id], index=L.index, dtype="object")
L["dr4_match"] = L.source_id.notna()
t = L[L.dr4_match].copy()
t["source_id"] = t.source_id.map(int)
t = t.merge(g, on="source_id", how="inner")
print("dtype", t.source_id.dtype, "rows", len(t), "matched", int(L.dr4_match.sum()), "dup DR4 ids", int(t.source_id.duplicated().sum()))
assert len(t) == L.dr4_match.sum() and t.source_id.isin(list(dr4_of.values())).all()
dup = t[t.source_id.duplicated(keep=False)]
if len(dup):
    print("LIFE objects sharing a DR4 source (first kept):", dup[["main_id", "source_id"]].values.tolist())
t = t.drop_duplicates("source_id")
for c in ("parallax", "phot_g_mean_mag", "bp_rp", "ruwe", "ra", "dec"):
    t[c] = pd.to_numeric(t[c])
t["m_host"] = pd.to_numeric(t.mass_st_value, errors="coerce")
t["mass_default"] = t.m_host.isna()
t.loc[t.mass_default, "m_host"] = 0.3
t["dist_pc_dr4"] = 1000 / t.parallax
t["within10"] = t.dist_pc_dr4 <= 10
# NSS rows (prereg PC1 uses Orbital / OrbitalAlternative / AstroSpectroSB1 with 30 < P < 3000 d, significance > 20)
rows = []
for tab in ("nss_two_body_orbit", "nss_two_body_orbit_supp"):
    for c in chunks(t.source_id):
        for r in q(f"SELECT source_id, solution_type, period, significance FROM gaiadr4.{tab} WHERE source_id IN ({c})"):
            rows.append(dict(r, table=tab))
for tab in ("nss_acceleration_astro",):
    for c in chunks(t.source_id):
        for r in q(f"SELECT source_id, solution_type, significance FROM gaiadr4.{tab} WHERE source_id IN ({c})"):
            rows.append(dict(r, table=tab))
nss = pd.DataFrame(rows)
nss.to_csv("data/nss.csv", index=False)
nss = nss.astype({"source_id": "int64"})
nss["period"] = pd.to_numeric(nss.get("period"), errors="coerce")
nss["significance"] = pd.to_numeric(nss.significance, errors="coerce")
t["nss_types"] = t.source_id.map(nss.groupby("source_id").solution_type.apply(lambda x: ";".join(sorted(set(x)))))
pc1 = nss[nss.solution_type.isin(["Orbital", "OrbitalAlternative", "AstroSpectroSB1"]) & nss.period.between(30, 3000)
          & (nss.significance > 20)]
t["pc1"] = t.source_id.isin(pc1.source_id)
# blend flag: another DR4 source within 2 arcsec with |dG| < 3
blend = set()
for i in range(0, len(t), 25):  # server rejects the self-join; batched cone searches instead
    ch = t.iloc[i:i + 25]
    cond = " OR ".join(f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {2 / 3600:.7f}))"
                       for r in ch.itertuples())
    nb_ = pd.DataFrame(q(f"SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE {cond}"))
    if not len(nb_):
        continue
    nb_ = nb_.astype({"source_id": "int64", "ra": float, "dec": float}).assign(
        phot_g_mean_mag=lambda x: pd.to_numeric(x.phot_g_mean_mag, errors="coerce"))
    for r in ch.itertuples():
        sep = np.hypot((nb_.ra - r.ra) * np.cos(np.deg2rad(r.dec)), nb_.dec - r.dec) * 3600
        o = nb_[(sep < 2) & (nb_.source_id != r.source_id) & ((nb_.phot_g_mean_mag - r.phot_g_mean_mag).abs() < 3)]
        if len(o):
            blend.add(r.source_id)
t["blend_flag"] = t.source_id.isin(blend)
t.to_csv("data/targets.csv", index=False)
print("targets with DR4 source:", len(t), "| unmatched:", int((~L.dr4_match).sum()), "| <=10 pc:", int(t.within10.sum()),
      "| PC1:", int(t.pc1.sum()), "| blend:", int(t.blend_flag.sum()), "| mass default:", int(t.mass_default.sum()),
      "| binary_flag:", t.binary_flag.astype(str).value_counts().to_dict())

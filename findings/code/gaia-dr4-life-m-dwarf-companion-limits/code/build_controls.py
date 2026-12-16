"""Controls (prereg 'Sample', amendment 1): LIFE M dwarfs 20-30 pc -> DR4, parallax_over_error > 20, bp_rp > 1.8, G 6-16,
RUWE < 1.4, no DR4 NSS row, not a target; 400 drawn (seed 20261215) matching the targets' G histogram in 1-mag bins.
Writes data/control_pool.csv, data/controls.csv."""
import os

import numpy as np
import pandas as pd

from taphelp import q

import csv
import io
import urllib.parse
import urllib.request


def gavo(adql):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql,
                                "MAXREC": "200000"}).encode()
    r = urllib.request.Request("https://dc.g-vo.org/tap/sync", d, {"User-Agent": "skydex-analysis"})
    return pd.DataFrame(list(csv.DictReader(io.StringIO(urllib.request.urlopen(r, timeout=300).read().decode()))))


def chunks(ids, n=400):
    ids = list(ids)
    for i in range(0, len(ids), n):
        yield ",".join(str(x) for x in ids[i:i + n])


T = pd.read_csv("data/targets.csv")
if not os.path.exists("data/control_pool.csv"):  # amendment 1: LIFE M dwarfs at 20-30 pc
    L = gavo("SELECT s.object_idref, i.id AS gaia_dr3 FROM life_td.star_basic AS s JOIN life_td.ident AS i "
             "ON s.object_idref=i.object_idref WHERE s.class_temp='M' AND s.dist_st_value>20 AND s.dist_st_value<=30 "
             "AND i.id LIKE 'Gaia DR3 %'").drop_duplicates("object_idref")
    d3 = [int(x.replace("Gaia DR3 ", "")) for x in L.gaia_dr3]
    COLS = "source_id, ra, dec, parallax, parallax_over_error, phot_g_mean_mag, bp_rp, ruwe"
    g = pd.concat([pd.DataFrame(q(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({c})")) for c in chunks(d3)])
    got = set(g.source_id.map(int))
    miss = [i for i in d3 if i not in got]
    nb = pd.concat([pd.DataFrame(q("SELECT dr3_source_id, source_id, angular_distance, probable_match FROM "
                                   f"gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({c})")) for c in chunks(miss)])
    nb = nb[nb.probable_match.str.lower() == "true"]
    new_ids = sorted(set(nb.source_id.map(int)) - got)
    if new_ids:
        g = pd.concat([g] + [pd.DataFrame(q(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({c})"))
                             for c in chunks(new_ids)])
    for c in COLS.split(", ")[1:]:
        g[c] = pd.to_numeric(g[c], errors="coerce")
    g = g[(g.parallax_over_error > 20) & (g.bp_rp > 1.8) & g.phot_g_mean_mag.between(6, 16) & (g.ruwe < 1.4)]
    g.drop_duplicates("source_id").to_csv("data/control_pool.csv", index=False)
P = pd.read_csv("data/control_pool.csv")
P = P[~P.source_id.isin(T.source_id)]
print("pool:", len(P))
rng = np.random.default_rng(20261215)
bins = np.arange(6, 17)
want = np.histogram(T.phot_g_mean_mag, bins)[0] / len(T) * 400
P["gb"] = np.digitize(P.phot_g_mean_mag, bins) - 1
draw = []
for b, n in enumerate(np.round(want).astype(int)):
    c = P[P.gb == b]
    draw.append(c.iloc[rng.permutation(len(c))[: 3 * n + 5]])  # oversample, then drop NSS rows
D = pd.concat(draw)
ids = list(D.source_id)
nss = set()
for i in range(0, len(ids), 400):
    s = ",".join(str(x) for x in ids[i:i + 400])
    for tab in ("nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro"):
        nss |= {int(r["source_id"]) for r in q(f"SELECT source_id FROM gaiadr4.{tab} WHERE source_id IN ({s})")}
D = D[~D.source_id.isin(nss)]
out = pd.concat([D[D.gb == b].head(n) for b, n in enumerate(np.round(want).astype(int))])
out.drop(columns="gb").to_csv("data/controls.csv", index=False)
print("controls:", len(out), "| NSS-dropped among drawn:", len(nss), "| per G bin:",
      out.gb.value_counts().sort_index().to_dict(), "| short of target:", int(round(want.sum())) - len(out))

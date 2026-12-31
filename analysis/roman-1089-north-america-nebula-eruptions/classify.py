"""Class and words for the opened list, by the rules of prereg.md and amendment A2. Nothing is decided by hand here.
usage: classify.py <RULES.json> <RULES_A2.json> <list.csv> <ukidss.parquet> <young.parquet> <Fang2020 tsv> <IRSA dir with g360, seip, awise> <wise visits.csv> <ztf dir> <SIMBAD tsv> <out csv>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
import classes as c
U, A = json.load(open(sys.argv[1])), json.load(open(sys.argv[2])); E = pd.read_csv(sys.argv[3], keep_default_na=True); E["known"] = E.known.fillna(""); u = pd.read_parquet(sys.argv[4]); young = pd.read_parquet(sys.argv[5]); I = Path(sys.argv[7]); V = pd.read_csv(sys.argv[8]); Z = Path(sys.argv[9])
assert (pd.read_csv(I / "targets.csv").name == E.id).all(), "the IRSA targets are not this list"
P = c.xy(E.ra, E.dec); d, i = cKDTree(c.xy(young.ra, young.dec)).query(P); E["lists"] = np.where(d < 1, young.src.values[i], ""); E["in_cloud"] = c.in_cloud(E.ra, E.dec, young, A)
# Fang+2020 table 6: excess but not members
b = next(x for x in Path(sys.argv[6]).read_text("utf-8", "replace").split("#Table\t")[1:] if x.split(":")[0].strip().endswith("table6")); L = [l.split("\t") for l in b.splitlines() if l and l[0] != "#"]; q = next(k for k, r in enumerate(L) if any("RAJ2000" in x for x in r)); H = [x.strip() for x in L[q]]
sx = lambda s, h: (lambda p: (-1 if p[0].startswith("-") else 1) * (abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600) * (15 if h else 1))(s.split()) if " " in s.strip() else float(s)
N6 = np.array([[sx(r[H.index("_RAJ2000")], True), sx(r[H.index("_DEJ2000")], False)] for r in L[q + 3:] if len(r) == len(H)]); E["not_member"] = cKDTree(c.xy(N6[:, 0], N6[:, 1])).query(P)[0] < 1
# infrared excess
S, src = c.spitzer(I, len(E)); n = lambda s: pd.to_numeric(s, errors="coerce").values.astype(float); j, h = n(E.j), n(E.h); ex = []
for e in (1, 2):
    k, ek = n(E[f"k{e}"]), n(E[f"e{e}"]); ex.append(np.where(np.isfinite(k + h + S.m1.values + S.m2.values), c.spitzer_excess(j, h, k, ek, S.m1.values, S.e1.values, S.m2.values, S.e2.values, A), np.nan))
with np.errstate(all="ignore"):
    E["spitzer_excess"] = np.nanmin(np.array(ex, float), axis=0)  # the epoch with the smaller excess decides
E["spitzer_source"] = src.values; E["i1"], E["i2"] = S.m1.values, S.m2.values
w = pd.read_csv(I / "awise.csv"); w["d"] = np.hypot((w.ra - E.ra.values[w.tid]) * c.C0, w.dec - E.dec.values[w.tid]) * 3600; w = w.sort_values("d").drop_duplicates("tid").set_index("tid").reindex(range(len(E)))
# does one source dominate the WISE beam?
pr = ((u.prim == 0) | (u.prim == u.fs)) if "prim" in u else pd.Series(True, u.index)  # the Cape Town copy has no frame-set columns
kk = u.k1.fillna(u.k2); up = u[pr & kk.notna()]; T = cKDTree(c.xy(up.ra, up.dec)); F = 10 ** (-.4 * kk[up.index].values); own = 10 ** (-.4 * np.nanmean(np.c_[n(E.k1), n(E.k2), n(E.k26)], axis=1)); sh = []
for a, J in enumerate(T.query_ball_point(P, A["wise"]["beam_radius_arcsec"])):
    J = np.asarray(J, int); far = np.hypot(*(T.data[J] - P[a]).T) > 1 if len(J) else np.zeros(0, bool); sh.append(F[J[far]].sum() / own[a])
E["others_in_beam"] = np.round(sh, 3); E["wise_ok"] = (E.others_in_beam < A["wise"]["others_flux_share_max"]) & (w.d.values < A["wise"]["position_max_arcsec"]); E["w1"], E["w2"] = n(w.w1mpro), n(w.w2mpro)
clean = w.cc_flags.astype(str).str.zfill(4).str[:2].eq("00").values; ew = [np.where(np.isfinite(n(E[f"k{e}"]) + h + E.w1.values + E.w2.values), c.wise_excess(j, h, n(E[f"k{e}"]), E.w1.values, E.w2.values, A) & clean & E.wise_ok.values, np.nan) for e in (1, 2)]
with np.errstate(all="ignore"):
    E["wise_excess"] = np.nanmin(np.array(ew, float), axis=0)
# WISE light curves, ZTF periods
rows = []
for k, r in E.iterrows():
    v = V[V.name == r.id]; o = c.wise_state(v, A) if r.wise_ok and len(v) else dict(visits=len(v), regular=False, long=0, since=None, size=None, band="", period=None); z = Z / f"z_{k}.csv"; zp = None; nz = 0
    if z.exists():
        q = pd.read_csv(z); q = q[(q.catflags < 32768)] if len(q) else q; nz = len(q)
        for _, g in q.groupby("oid"):  # nightly medians of each ZTF light curve
            g = g.groupby(g.mjd.astype(int)).agg(t=("mjd", "mean"), m=("mag", "median"), e=("magerr", "median")); ok, p = c.regular(g.t, g.m, g.e, A)
            if ok and (zp is None or p[1] > zp[1]):
                zp = p
    rows.append(dict(wise_visits=o["visits"], wise_regular=o["regular"], wise_long=o["long"], wise_since=o["since"], wise_size=o["size"], wise_band=o["band"], ztf_points=nz, ztf_period=round(zp[0], 1) if zp else None, ztf_share=round(zp[1], 3) if zp else None))
E = E.join(pd.DataFrame(rows))
s = pd.read_csv(sys.argv[10], sep="\t"); g = s[s.otype.str.strip().isin(["Mi*", "Mi?", "LP*", "LP?", "C*", "C*?", "AB*", "AB?", "OH*"])]; d, i = cKDTree(c.xy(g.ra, g.dec)).query(P); E["giant_list"] = np.where(d < 2, g.main_id.values[i] + " " + g.otype.values[i], "")
E["regular"] = E.wise_regular | E.ztf_period.notna(); excess = (E.spitzer_excess == 1) | (E.wise_excess == 1)
E["class"] = np.where(E.not_member, "unclassified", np.where((E.giant_list != "") | E.regular, "likely giant", np.where((E.lists != "") | (excess & E.in_cloud), "likely young", "unclassified")))
# words
K = np.c_[n(E.k1), n(E.k2)]; R = n(E.k26); q = U["eruption"]["k_mag"]
with np.errstate(all="ignore"):
    br, fa = R <= np.nanmin(K, axis=1) - q, R >= np.nanmax(K, axis=1) + q
yng = E["class"] == "likely young"; E["words"] = np.where(yng & br & (E.wise_long > 0), "long eruption candidate", np.where(yng & br, "recent brightening, duration unknown", np.where(yng & fa & (E.wise_long < 0), "long fade", "variable by 1 mag or more")))
E.to_csv(sys.argv[11], index=False); print(pd.crosstab(E["class"], [E.known != "", E.words]).to_string())

"""Known-candidate recovery for the lens search: download eight published lens-candidate catalogues whole from VizieR
(CfA mirror; no position is sent), match them to the 936 searched cells (rounds 2 and 3) and to the target list, and
report for each hit: target or not, kept/vetoed, arc score, viewed and graded. Also: which program-1020 fields each
catalogue has entries near (coverage), and matches to all A/B/C-graded reals of both rounds.

Usage: python -I o3_knownrecov.py
Writes o3/ext/lenscat_<id>.tsv (raw downloads) and o3/knownrecov.csv.
"""
import os, re, urllib.parse, urllib.request, numpy as np, pandas as pd
from scipy.spatial import cKDTree
CATS = {"J/ApJS/232/15": "Diehl+2017 (DES)", "J/ApJS/243/17": "Jacobs+2019 (DES)", "J/ApJ/894/78": "Huang+2020 (DECaLS)",
        "J/ApJ/909/27": "Huang+2021 (DESI Legacy Surveys)", "J/A+A/668/A73": "Rojas+2022 (DES)", "J/ApJS/259/27": "O'Donnell+2022 (DES)",
        "J/ApJ/954/68": "Zaborowski+2023 (DELVE)", "J/MNRAS/484/5330": "Jacobs+2019b (DES)"}
def fetch(src):
    out = f"o3/ext/lenscat_{src.replace('/', '_').replace('+', 'p')}.tsv"
    if not os.path.exists(out):
        p = {"-source": src, "-out.max": "unlimited", "-out.add": "_RAJ,_DEJ", "-oc.form": "d"}
        t = urllib.request.urlopen(urllib.request.Request("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(p), headers={"User-Agent": "python-urllib"}), timeout=600).read().decode("utf-8", "replace")
        open(out, "w", encoding="utf-8").write(t)
    t = open(out, encoding="utf-8").read(); rows = []
    for blk in re.split(r"\n(?=#RESOURCE|#Table)", t):
        name = next((l.split(":", 1)[1].strip() for l in blk.splitlines() if l.startswith("#Name:")), None)
        L = [l for l in blk.splitlines() if l.strip() and not l.startswith("#")]
        i = next((k for k, l in enumerate(L) if set(l.replace("\t", "")) <= {"-", " "} and "-" in l), None)
        if i is None or name is None: continue
        h = [x.strip() for x in L[0].split("\t")]
        if "_RAJ2000" not in h: continue
        for l in L[i + 1:]:
            v = dict(zip(h, [x.strip() for x in l.split("\t")]))
            try: rows.append((name, float(v["_RAJ2000"]), float(v["_DEJ2000"]), next((v[k] for k in h if k not in ("_RAJ2000", "_DEJ2000", "RAJ2000", "DEJ2000") and v.get(k)), "")))
            except (ValueError, KeyError): pass
    return pd.DataFrame(rows, columns=["table", "ra", "dec", "label"])
C = pd.read_csv("o3/cells.csv").set_index("cell")
S2, S3 = set(pd.read_csv("o3/cells_pick.csv").cell), set(pd.read_csv("o3/cells_pick3.csv").cell)
fields = sorted(set(c[:6] for c in C.index)); fc = {f: (C[C.index.str[:6] == f][["ra0", "ra1"]].values.mean() % 360, C[C.index.str[:6] == f][["dec0", "dec1"]].values.mean()) for f in fields}
T = pd.read_csv("o3/targets.csv", usecols=["k", "ra", "dec", "cell", "m158"]).astype({"k": str}).drop_duplicates("k")
def xyz(ra, dec):
    r, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
tT = cKDTree(xyz(T.ra.values, T.dec.values))
R2, R3 = pd.read_csv("o3/final_real.csv").astype({"k": str}), pd.read_csv("o3/r3_real.csv").astype({"k": str})
K2 = pd.read_csv("o3/view_key.csv").astype({"k": str}); K2 = K2[K2.iid.isna()].merge(pd.read_csv("o3/grades_clean.csv"), on="view_id", how="left")
K3 = pd.read_csv("o3/r3view_key.csv").astype({"k": str}); K3 = K3[K3.kind != "inj"].merge(pd.read_csv("o3/r3_grades_full.csv"), on="view_id", how="left")
hits, allcat = [], []
for src, ref in CATS.items():
    D = fetch(src); D = D.drop_duplicates(["ra", "dec"]); allcat.append(D.assign(src=src))
    near = {f: int((np.degrees(np.arccos(np.clip(xyz(D.ra.values, D.dec.values) @ xyz(np.array([fc[f][0]]), np.array([fc[f][1]])).T, -1, 1)))[:, 0] < 1.0).sum()) for f in fields}
    cov = [f for f, n in near.items() if n > 0]
    inside = []
    for r in D.itertuples():
        ra = r.ra
        m = C[(C.dec0 <= r.dec) & (C.dec1 >= r.dec) & (((C.ra0 <= ra) & (C.ra1 >= ra)) | ((C.ra0 <= ra - 360) & (C.ra1 >= ra - 360)))]
        cs = [c for c in m.index if c in S2 or c in S3]
        if cs: inside.append((r, cs))
    print(f"{src:<18} {ref:<34} {len(D):6d} entries; program-1020 fields with an entry within 1 deg of the field centre: {cov or 'none'}; "
          f"entries inside a searched cell: {len(inside)}")
    for r, cs in inside:
        d, j = tT.query(xyz(np.array([r.ra]), np.array([r.dec]))); d = np.degrees(d[0]) * 3600; tk = T.iloc[j[0]]
        row = dict(src=src, ref=ref, table=r.table, label=r.label, ra=r.ra, dec=r.dec, cells=";".join(cs), round=("2" if any(c in S2 for c in cs) else "") + ("3" if any(c in S3 for c in cs) else ""),
                   nearest_target_sep=round(d, 2), target_k=tk.k if d < 1.5 else "", target_m158=tk.m158 if d < 1.5 else np.nan)
        if d < 1.5:
            for nm, RR, KK in (("r2", R2, K2), ("r3", R3, K3)):
                x = RR[RR.k == tk.k]
                if len(x): row[f"{nm}_veto"] = x.veto.fillna("").iloc[0] or "kept"; row[f"{nm}_arc"] = round(float(x.arc.iloc[0]), 1)
                g = KK[KK.k == tk.k]
                if len(g): row[f"{nm}_view"] = g.view_id.iloc[0]; row[f"{nm}_grade"] = g.grade.fillna("N").iloc[0]
        hits.append(row); print("    ", {k: v for k, v in row.items() if k not in ("src", "ref")})
H = pd.DataFrame(hits); H.to_csv("o3/knownrecov.csv", index=False)
print(f"\nhits inside searched cells: {len(H)}; on a target (< 1.5\"): {int((H.nearest_target_sep < 1.5).sum()) if len(H) else 0}")
# graded reals of both rounds vs all catalogue entries (within 3")
A = pd.concat(allcat, ignore_index=True); tA = cKDTree(xyz(A.ra.values, A.dec.values))
G2 = K2[K2.grade.isin(["A", "B", "C"])].merge(T[["k", "ra", "dec"]], on="k").assign(rnd=2)
G3 = K3[K3.grade.isin(["A", "B", "C"])].merge(T[["k", "ra", "dec"]], on="k").assign(rnd=3)
G = pd.concat([G2, G3], ignore_index=True); d, j = tA.query(xyz(G.ra.values, G.dec.values)); d = np.degrees(d) * 3600
print(f"A/B/C-graded reals (both rounds): {len(G)}; within 3\" of any catalogue entry: {int((d < 3).sum())}")
for i in np.flatnonzero(d < 3): print("    ", G.iloc[i][["rnd", "view_id", "grade"]].to_dict(), A.iloc[j[i]][["src", "label"]].to_dict(), f"{d[i]:.2f}\"")

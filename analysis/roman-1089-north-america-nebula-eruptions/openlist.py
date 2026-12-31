"""Opens the list ONCE, after the three gates have passed (it refuses otherwise): changed sources and appeared sources, merged, movers removed, known ones labelled.
usage: openlist.py <RULES.json> <gate log> <states.parquet> <match dir> <2MASS dir> <halo.json> <known csv> <lists dir> <out csv>"""
import sys, json, glob, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
from select_k import xy, halo_mask, FAINT
U = json.load(open(sys.argv[1])); g = Path(sys.argv[2]).read_text()
for n in ("G1", "G2", "G3"):
    if not re.search(rf"^{n}.*PASS", g, re.M):
        raise SystemExit(f"{n} has not passed: the list stays closed")
X = pd.read_parquet(sys.argv[3]); tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[5] + "/s*.csv"))], ignore_index=True); halo = json.load(open(sys.argv[6]))
X[X.once & (X.st1 == 0) & (X.st2 == 0)].to_csv(Path(sys.argv[9]).with_name("list_once.csv"), index=False)  # A6: seen in K once, nothing in Roman: listed apart, not counted
c = X[(X.st1 != 0) | (X.st2 != 0)].copy(); c["kind"] = np.where((c.st1 > 0) | (c.st2 > 0), "brighter", "fainter"); c.loc[((c.st1 > 0) & (c.st2 < 0)) | ((c.st1 < 0) & (c.st2 > 0)), "kind"] = "both ways"
c["tier"] = np.where(((c.st1 != 0) & (c.t1 == "A")) | ((c.st2 != 0) & (c.t2 == "A")), "A", "B"); c["k26"] = np.where(c.kind == "fainter", c.y, c.s)
# appeared
A = pd.concat([pd.read_parquet(f).assign(file=Path(f).stem[4:]) for f in sorted(glob.glob(sys.argv[4] + "/app_*.parquet"))], ignore_index=True); zp = {}
for f in sorted(glob.glob(sys.argv[4] + "/r01*.parquet")):
    z = pd.read_parquet(f, columns=["file", "zp"]); zp[z.file.iloc[0]] = z.zp.iloc[0]
A["k"] = 31.4 - 2.5 * np.log10(A.fl) - A.file.map(zp); A = A[A.psf & (A.gof <= 1000) & A.k.between(U["roman_bright_limit_k"], U["appeared_max_k"])]
ap = []
for e in (1, 2):
    q = A[(A[f"d{e}"] > U["appeared_radius_arcsec"]) & (A[f"cov{e}"] >= 3) & ~(A[f"kb{e}"] <= A.k + 1)].reset_index(drop=True)
    if not len(q):
        continue
    P = xy(q.ra, q.dec); lab = np.arange(len(q))
    for i, j in sorted(cKDTree(P).query_pairs(.4)):
        lab[lab == lab[j]] = lab[i]
    h = q.groupby(lab).agg(ra=("ra", "median"), dec=("dec", "median"), k26=("k", "median"), dk=("k", lambda s: s.max() - s.min()), n=("k", "size"), ext=("ext", "mean"), gof=("gof", "median")).reset_index(drop=True); h["epoch"] = e; ap.append(h[h.n >= 2])
ap = pd.concat(ap, ignore_index=True) if ap else pd.DataFrame(columns=["ra", "dec", "k26", "dk", "n", "ext", "gof", "epoch"]); ap = ap[halo_mask(ap.ra, ap.dec, tm, halo)]; mvr = X[X.mover]; Tm = cKDTree(xy(mvr.ra, mvr.dec)) if len(mvr) else None
if Tm is not None and len(ap):  # the new place of a star already recognised as a mover
    km = mvr[["k1", "k2"]].mean(axis=1).values; ap = ap[[not any(abs(km[b] - k) <= U["partner_mag"] for b in J) for J, k in zip(Tm.query_ball_point(xy(ap.ra, ap.dec), U["partner_radius_arcsec"]), ap.k26)]]
ap["tier"] = np.where(ap.dk <= U["exposure_agree_mag"], "A", "B"); ap["kind"] = "appeared"
D = pd.concat([c, ap], ignore_index=True); D["prio"] = (D.tier != "A") * 2 + (D.kind == "appeared"); D = D.sort_values("prio").reset_index(drop=True); P = xy(D.ra, D.dec); lab = np.arange(len(D))
for i, j in sorted(cKDTree(P).query_pairs(1.0)):
    lab[lab == lab[j]] = lab[i]
D["star"] = lab; E = D.drop_duplicates("star").set_index("star").sort_index(); E["rows"] = D.groupby("star").size(); E = E.reset_index(drop=True)
van = E[(E.kind == "fainter") & (E.s >= FAINT)]; new = E[E.kind == "appeared"]; mov = set()
if len(van) and len(new):
    kv = van.k1.fillna(van.k2).values; Tn = cKDTree(xy(new.ra, new.dec))
    for a, J in enumerate(Tn.query_ball_point(xy(van.ra, van.dec), U["partner_radius_arcsec"])):
        for b in J:
            if abs(kv[a] - new.k26.values[b]) <= U["partner_mag"]:
                mov |= {van.index[a], new.index[b]}
E["mover"] = E.index.isin(mov); K = pd.read_csv(sys.argv[7]); d, i = cKDTree(xy(K.ra, K.dec)).query(xy(E.ra, E.dec)); E["known"] = np.where(d < U["known_match_arcsec"], K.name.values[i] + " | " + K.source.values[i], "")
for f, t, tag in (("J_AJ_163_263.tsv", "J_AJ_163_263_table2", "Hillenbrand2022"), ("J_ApA_627_A135.tsv", "J_A_A_627_A135_table2", "Bhardwaj2019")):
    b = next(x for x in (Path(sys.argv[8]) / f).read_text("utf-8", "replace").split("#Table\t")[1:] if x.split(":")[0].strip() == t); L = [l.split("\t") for l in b.splitlines() if l and l[0] != "#"]; q = next(k for k, r in enumerate(L) if "_RAJ2000" in r); H = L[q]
    v = np.array([[float(r[H.index("_RAJ2000")]), float(r[H.index("_DEJ2000")])] for r in L[q + 3:] if len(r) == len(H)]); d, _ = cKDTree(xy(v[:, 0], v[:, 1])).query(xy(E.ra, E.dec)); E.loc[d < 2, "known"] += f" | {tag}"
    print(tag, len(v), "rows")
E = E.sort_values("ra").reset_index(drop=True); E.insert(0, "id", [f"N{i+1:03d}" for i in range(len(E))]); E.to_csv(sys.argv[9], index=False)
print("stars", len(E), "movers", E.mover.sum(), "known", (E.known != "").sum()); print(E.groupby(["kind", "tier"]).size().to_string()); print("within 1 arcsec of a listed young star", (E.dyoung < 1).sum())

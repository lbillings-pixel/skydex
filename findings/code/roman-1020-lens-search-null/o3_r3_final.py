"""Round-3 summary numbers: unique galaxies (positions within 0.5"), repeats in the view list, grade agreement for
galaxies viewed twice, combined recall (host-excluded score recall x eye recall), nominal area and a rough expectation.

Usage: python -I o3_r3_final.py
"""
import numpy as np, pandas as pd
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
CUT, TOL = 16.6, 0.5
T = pd.read_csv("o3/targets.csv", usecols=["k", "ra", "dec"]).astype({"k": str}).drop_duplicates("k")
def xyz(ra, dec):
    r, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def groups(df):
    """Group label per row: rows within TOL arcsec of each other (transitively) share a label."""
    P = xyz(df.ra.values, df.dec.values); pairs = cKDTree(P).query_pairs(np.radians(TOL / 3600), output_type="ndarray")
    n = len(df); A = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])) if len(pairs) else ([], ([], [])), shape=(n, n))
    return connected_components(A, directed=False)[1]
R3 = pd.read_csv("o3/r3_real.csv").astype({"k": str}).merge(T, on="k"); K3 = R3[R3.veto.fillna("") == ""].reset_index(drop=True)
K3["g"] = groups(K3); P3 = K3[K3.arc >= CUT]
print(f"round 3: kept {len(K3)} rows = {K3.g.nunique()} unique galaxies; passing {len(P3)} rows = {P3.g.nunique()} unique")
R2 = pd.read_csv("o3/final_real.csv").astype({"k": str}).merge(T, on="k"); K2 = R2[R2.veto.fillna("") == ""]
both = pd.concat([K2.assign(rnd=2), K3.drop(columns="g").assign(rnd=3)], ignore_index=True); both["g"] = groups(both)
print(f"rounds 2+3: kept {len(both)} rows = {both.g.nunique()} unique galaxies; "
      f"round-3 kept galaxies also kept in round 2: {len(set(both[both.rnd == 3].g) & set(both[both.rnd == 2].g))}")
# view list repeats by position (reals and injection hosts)
V = pd.read_csv("o3/r3view_key.csv").astype({"k": str}).merge(T, on="k"); V["g"] = groups(V)
rep = V[V.g.duplicated(keep=False)].sort_values("g")
print(f"view list: {len(V)} panels, {V.g.nunique()} distinct galaxies; panels sharing a galaxy: {len(rep)}")
G = pd.read_csv("o3/r3_grades_full.csv"); rep = rep.merge(G, on="view_id")
if len(rep): print(rep[["view_id", "kind", "k", "grade"]].to_string(index=False))
# grade agreement with round 2 for galaxies viewed in both rounds (reals only)
R2g = pd.read_csv("o3/view_key.csv").astype({"k": str}); R2g = R2g[R2g.iid.isna()].merge(pd.read_csv("o3/grades_clean.csv"), on="view_id", how="left")
R2g["grade"] = R2g.grade.fillna("N"); R2g = R2g.merge(T, on="k")
V3 = V[V.kind != "inj"].merge(G, on="view_id"); X = pd.concat([R2g.assign(rnd=2), V3.assign(rnd=3)], ignore_index=True); X["g2"] = groups(X)
tw = X[X.g2.duplicated(keep=False)].sort_values("g2")
print(f"galaxies viewed as reals in both rounds: {tw.g2.nunique()}"); print(tw[["rnd", "view_id", "k", "grade"]].to_string(index=False))
# recall
I3 = pd.read_csv("o3/r3_inj.csv").astype({"k": str}).merge(R3[["cell", "k", "arc"]].rename(columns={"arc": "host_arc"}), on=["cell", "k"])
s = I3[I3.host_arc < CUT]; sr = (s.arc >= CUT).mean(); sb = (s[s.m158_arc < 23.5].arc >= CUT).mean(); sf = (s[s.m158_arc >= 23.5].arc >= CUT).mean()
U = pd.read_csv("o3/r3view_key.csv").merge(G, on="view_id"); U = U[U.kind == "inj"].merge(I3[["iid", "m158_arc"]], on="iid")
ab = U.grade.isin(["A", "B"]); e_all = ab.mean(); e_b = ab[U.m158_arc < 23.5].mean(); e_f = ab[U.m158_arc >= 23.5].mean()
print(f"score recall (hosts not passing alone): all {sr:.3f}, arcs <23.5 {sb:.3f}, >=23.5 {sf:.3f}")
print(f"eye recall A/B on viewed injections: all {e_all:.2f} ({int(ab.sum())}/{len(U)}), <23.5 {e_b:.2f}, >=23.5 {e_f:.2f} (n={int((U.m158_arc >= 23.5).sum())})")
print(f"combined (upper bound; viewing not effectively blind): all {sr * e_all:.3f}, arcs <23.5 {sb * e_b:.3f}, >=23.5 {sf * e_f:.3f}")
A_CELL = (5000 * 0.056 / 3600) ** 2; area = 677 * A_CELL
print(f"nominal area: 677 cells x {A_CELL:.5f} = {area:.2f} deg2 (cells overlap; same convention as round 2's 1.57)")
print(f"rough expectation: 7.9 grade-A/B lenses per deg2 (Euclid Q1) x {area:.2f} = {7.9 * area:.0f} before target-list and recall losses; "
      f"x combined recall {sr * e_all:.2f} = {7.9 * area * sr * e_all:.1f} (order of magnitude; ignores target-list losses, so an upper figure)")

"""K of star 10632 in December 2026 from field stars as red as itself (made after the red team's first review; exploratory).
Red stars: F150W - F212N of 1.0-1.5 (AB, December 2026), a UKIRT/WFCAM K (Javadi et al. 2015, mean of 2005-07) within 0.25 arcsec, star 10632 left out.
Sample A: K 14.5-17.2 (as in the first version of this page). Sample B: any K. The least variable: UKIRT index Var-L below 0.5, in sample B.
usage: redstars.py <phatter_bright.csv> <proc dir> <wfcam.tsv> <kconv.json> <red_stars.csv> <kred.json>"""
import csv, json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mos  # noqa: E402
D, H, G = mos.stars(sys.argv[1]); star = 10632; faint = json.load(open(sys.argv[4]))["faintest_earlier_k"]
L = [l.rstrip("\n").split("\t") for l in open(sys.argv[3], encoding="utf-8", errors="replace") if l.strip() and not l.startswith("#")]; h = [q.strip() for q in L[0]]; W = [[q.strip() for q in l] for l in L[3:]]
c = lambda n: np.array([float(r[h.index(n)]) if r[h.index(n)] else np.nan for r in W])
ra, de, K, V = np.degrees(c("RAJ2000")), np.degrees(c("DEJ2000")), c("Kmag"), c("Var-L"); xy = lambda a, d: np.c_[(np.asarray(a) - 23.45) * .8605, np.asarray(d) - 30.6] * 3600
z = np.load(f"{sys.argv[2]}/m_f212n_o009.npz"); y = np.load(f"{sys.argv[2]}/m_f150w_o009.npz"); i = z["idx"]; Y = dict(zip(y["idx"].tolist(), y["mag"].tolist())); m = z["mag"]
col = np.array([Y.get(int(a), np.nan) for a in i]) - m; d, j = cKDTree(xy(ra, de)).query(xy(D["ra"][i], D["dec"][i])); red = (col >= 1) & (col < 1.5) & (d < .25) & np.isfinite(K[j]) & np.isfinite(m) & (i != star)
R = [dict(row=int(i[n]), ra=round(float(D["ra"][i[n]]), 5), dec=round(float(D["dec"][i[n]]), 5), f150w_f212n=round(float(col[n]), 3), f212n=round(float(m[n]), 3), ukirt_k=float(K[j][n]), var_l=float(V[j][n])) for n in np.nonzero(red)[0]]
with open(sys.argv[5], "w", newline="", encoding="utf8") as f: w = csv.DictWriter(f, list(R[0]), lineterminator="\n"); w.writeheader(); w.writerows(R)
s = i == star; F = round(float(m[s][0]), 3); out = dict(star_f212n=F, star_colour=round(float(col[s][0]), 3))
def add(name, sel):
    q = np.array([r["ukirt_k"] - r["f212n"] for r in R if sel(r)]); v = float(np.median(q)); out[name] = dict(stars=len(q), zero_point=round(v, 2), scatter=round(float(1.4826 * np.median(abs(q - v))), 2), k_2026=round(F + v, 2), fainter=round(F + v - faint, 2))
A = lambda r: 14.5 < r["ukirt_k"] < 17.2
add("A", A); add("B", lambda r: True); add("least variable", lambda r: r["var_l"] < .5); add("most variable", lambda r: r["var_l"] >= 2); add("least variable in A", lambda r: A(r) and r["var_l"] < .5)
json.dump(out, open(sys.argv[6], "w"), indent=1); print(json.dumps(out, indent=1))

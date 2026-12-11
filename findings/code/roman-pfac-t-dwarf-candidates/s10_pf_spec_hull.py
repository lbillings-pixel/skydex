"""Geometry pre-flight per exposure of a specs list (amendment S10; WCS, field model and catalogue only, no pixel read):
undispersed position of the target, model a and t_blue (with the exposure's pointing-group offset), whether the exposure
is in the model, whether (x0, y0) lies inside the convex hull of the model's stars (same star set as pf_spec_preflight.py:
scatter <= 0.6, frac_rows >= 0.6), distance to the nearest 3 such stars, whether the trace rows t_blue - 30 ..
t_blue + 230 and columns x0 + a +- 60 are on the array (4 .. 4091), and the model's selected-degree LOO rms of a and t_blue.
Usage: python -I pf_spec_hull.py <target name> <specs file>"""
import sys, os, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf
from scipy.spatial import ConvexHull
from matplotlib.path import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pf_spec_fm as F

name, specf = sys.argv[1], sys.argv[2]
ra, de, _ = F.target_coords(name)
for spec in [l.strip() for l in open(specf) if l.strip()]:
    npz, wcsf, fmf = spec.split(":"); exp = os.path.basename(npz)[:-4]
    with asdf.open(wcsf) as af: w = af.tree["roman"]["wcs_l2"]
    x0, y0 = w.invert(ra, de, with_bounding_box=False)
    fm = F.FieldModel(fmf); mod = json.load(open(fmf))
    a, tb = float(fm("a", x0, y0, exp)), float(fm("t_blue", x0, y0, exp))
    grp = {e: g for g, es in mod.get("groups", {}).items() for e in es}
    st = pd.read_csv(fmf.replace("_model.json", "_stars.csv"))
    G = st[(st.scatter <= 0.6) & (st.frac_rows >= 0.6)].drop_duplicates("star")
    pts = G[["x0", "y0"]].values; h = ConvexHull(pts)
    inside = Path(pts[h.vertices]).contains_point((x0, y0))
    dmin = np.sort(np.hypot(pts[:, 0] - x0, pts[:, 1] - y0))[:3]
    rows_ok = (y0 - (tb + 230) >= 4) and (y0 - (tb - 30) <= 4091)
    cols_ok = (x0 + a - 60 >= 4) and (x0 + a + 60 <= 4091)
    loo = {q: mod["models"][f"{q}_deg{mod['selected'][q]}"]["loo_rms"] for q in ("a", "t_blue")}
    print(f"{exp} [{os.path.basename(fmf)[:-17]}]: x0 {x0:.1f} y0 {y0:.1f}; a {a:.1f} t_blue {tb:.1f}; in model {exp in grp}; "
          f"inside hull of {len(G)} stars {inside}, nearest {np.round(dmin).astype(int).tolist()} px; on array rows {rows_ok} cols {cols_ok}; "
          f"LOO a {loo['a']:.2f} t_blue {loo['t_blue']:.2f}")

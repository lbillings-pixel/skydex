"""Program 1088 (CAR-919 dithered grism/prism, 2026-10-17) coverage of the PFAC candidates: reads the s_region
polygon of each detector's WCS file (<dir>/w_<exp>_wfiNN.asdf, downloaded from the public bucket) and tests whether
each candidate's position lies inside, with its distance to the nearest edge in arcsec (spectra of sources near an
edge can fall off the detector). Usage: python -I pf_g1088.py <wcs_dir> pf/candidates_final.csv"""
import glob, os, re, sys
import numpy as np, pandas as pd
from matplotlib.path import Path
rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[1], "w_*.asdf"))):
    t = open(f, "rb").read().decode("latin-1")
    m = re.search(r"s_region: POLYGON ICRS\s+([-0-9.\s]+)", t)
    v = np.array(m.group(1).split(), float).reshape(-1, 2)
    rows.append((os.path.basename(f), v))
C = pd.read_csv(sys.argv[2])
out = []
for r in C.itertuples():
    cov = {"grism": [], "prism": []}
    for name, v in rows:
        x = (v[:, 0] - r.ra) * np.cos(np.radians(r.dec)) * 3600; y = (v[:, 1] - r.dec) * 3600
        if Path(np.c_[x, y]).contains_point((0, 0)):
            n = len(x)
            dmin = min(abs((x[(i + 1) % n] - x[i]) * (-y[i]) - (y[(i + 1) % n] - y[i]) * (-x[i]))
                       / np.hypot(x[(i + 1) % n] - x[i], y[(i + 1) % n] - y[i]) for i in range(n))
            kind = "grism" if name.startswith("w_grism") else "prism"
            cov[kind].append((name, dmin))
    g, p_ = cov["grism"], cov["prism"]
    g30 = [d for _, d in g if d >= 30]
    out.append(dict(tier=r.tier, name=r.name, m_f129=round(r.m_f129, 2), grism_exp=len(g), grism_exp_edge30=len(g30),
                    grism_s=round(190.22 * len(g)), prism_exp=len(p_), dets=",".join(sorted(set(n.split("_")[-1].split(".")[0] for n, _ in g)))))
O = pd.DataFrame(out)
print(O.to_string(index=False))
print("covered by >= 1 grism exposure:", int((O.grism_exp > 0).sum()), "of", len(O), "| tier A:", int(((O.grism_exp > 0) & (O.tier == "A")).sum()), "of 9")

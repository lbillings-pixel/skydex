"""Coverage of the eight lens-candidate catalogues (o3/ext/lenscat_*.tsv, from o3_knownrecov.py) over the searched
program-1020 fields: per field (cells of rounds 2-3), the number of entries of each catalogue within 3 and 6 deg of the
field centre. Lens lists are sparse (~0.1-0.3 per deg2), so an empty 1-deg circle says little; an empty 6-deg circle
says the field is outside that survey. Usage: python -I o3_lenscov.py"""
import glob, re, numpy as np, pandas as pd
C = pd.read_csv("o3/cells.csv"); S = set(pd.read_csv("o3/cells_pick.csv").cell) | set(pd.read_csv("o3/cells_pick3.csv").cell)
C = C[C.cell.isin(S)]; C["f"] = C.cell.str[:6]
xyz = lambda ra, dec: np.c_[np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))]
cats = {}
for p in sorted(glob.glob("o3/ext/lenscat_*.tsv")):
    t = open(p, encoding="utf-8").read(); pts = []
    for blk in re.split(r"\n(?=#RESOURCE|#Table)", t):
        L = [l for l in blk.splitlines() if l.strip() and not l.startswith("#")]
        if not L or "_RAJ2000" not in L[0]: continue
        h = [x.strip() for x in L[0].split("\t")]; i = next(k for k, l in enumerate(L) if set(l.replace("\t", "")) <= {"-", " "} and "-" in l)
        for l in L[i + 1:]:
            v = dict(zip(h, [x.strip() for x in l.split("\t")]))
            try: pts.append((float(v["_RAJ2000"]), float(v["_DEJ2000"])))
            except (KeyError, ValueError): pass
    a = np.unique(np.array(pts), axis=0); cats[p.split("lenscat_")[1][:-4]] = xyz(a[:, 0], a[:, 1])
print("field   n_cells  centre(ra,dec)   " + "  ".join(f"{k[:14]:>14}" for k in cats) + "   (entries within 3 / 6 deg)")
none6 = []
for f, g in C.groupby("f"):
    ra = (g[["ra0", "ra1"]].values.mean()) % 360; dec = g[["dec0", "dec1"]].values.mean(); v = xyz(np.array([ra]), np.array([dec]))
    cnt = {k: (int((np.degrees(np.arccos(np.clip(P @ v.T, -1, 1)))[:, 0] < 3).sum()), int((np.degrees(np.arccos(np.clip(P @ v.T, -1, 1)))[:, 0] < 6).sum())) for k, P in cats.items()}
    if all(b == 0 for _, b in cnt.values()): none6.append(f)
    print(f"{f}  {len(g):5d}  ({ra:6.1f},{dec:+5.1f})  " + "  ".join(f"{a:>6d}/{b:<7d}" for a, b in cnt.values()))
print(f"fields with no entry of any list within 6 deg: {len(none6)} of {C.f.nunique()}: {none6}; their cells: {int(C.f.isin(none6).sum())} of {len(C)}")

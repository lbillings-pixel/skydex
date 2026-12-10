"""Which Roman imaging fields fall inside Euclid Q1 / DR1 MER tiles (VIS, level 3)?
Inputs: Roman field table (from inv/exposures.tsv grouped to ~1 deg) and Euclid tile footprints (IRSA TAP, EWKB hex polygons).
Usage: python -I eu_overlap.py roman_fields.csv euclid_tiles_dr1.csv euclid_tiles_q1.csv out.csv"""
import sys, struct, numpy as np, pandas as pd

def poly(h):
    b = bytes.fromhex(h); o = '<' if b[0] == 1 else '>'
    t = struct.unpack(o + 'I', b[1:5])[0]; i = 5 + (4 if t & 0x20000000 else 0)
    nr = struct.unpack(o + 'I', b[i:i + 4])[0]; i += 4
    n = struct.unpack(o + 'I', b[i:i + 4])[0]; i += 4
    xy = np.frombuffer(b[i:i + 16 * n], dtype=o + 'f8').reshape(n, 2)
    return xy

def inside(ra, dec, xy):
    ra0, de0 = xy[:, 0].mean(), xy[:, 1].mean()
    dx = ((xy[:, 0] - ra0 + 180) % 360 - 180) * np.cos(np.radians(de0)); dy = xy[:, 1] - de0
    px = ((ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(de0)); py = dec - de0
    if abs(px) > 2 or abs(py) > 2: return False
    c = False
    for k in range(len(dx) - 1):
        if (dy[k] > py) != (dy[k + 1] > py) and px < (dx[k + 1] - dx[k]) * (py - dy[k]) / (dy[k + 1] - dy[k]) + dx[k]: c = not c
    return c

F = pd.read_csv(sys.argv[1])
for lab, path in (("dr1", sys.argv[2]), ("q1", sys.argv[3])):
    T = pd.read_csv(path); P = [poly(h) for h in T.poly]
    cen = np.array([p[:-1].mean(0) for p in P])
    hits = []
    for ra, dec in zip(F.ra, F.dec):
        d = np.hypot(((cen[:, 0] - ra + 180) % 360 - 180) * np.cos(np.radians(dec)), cen[:, 1] - dec)
        hits.append(sum(inside(ra, dec, P[j]) for j in np.where(d < 1.5)[0]))
    F[f"tiles_{lab}"] = hits
    print(lab, "tiles:", len(T), "| Roman fields inside:", int((F[f"tiles_{lab}"] > 0).sum()), "of", len(F))
F.to_csv(sys.argv[4], index=False)
S = F[(F.tiles_dr1 > 0) | (F.tiles_q1 > 0)].sort_values("n", ascending=False)
print(S.to_string())

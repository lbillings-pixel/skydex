"""Audit (2026-12-14) of two things the first posting of the lens search got wrong or left out.

1. o3_targets.py keeps one row per galaxy over ALL sky cells (drop_duplicates("k"), brightest row first) before the cells
   to fetch are chosen. Sky cells overlap (100 px margins; in some fields two grids of opposite handedness; neighbouring
   fields), so a galaxy that lies inside a searched cell can be assigned to an unsearched cell and is then never scored.
2. The quoted area was cells x nominal cell area; overlapping cells were counted more than once.

Method. Each cell's pixel-to-sky map is fitted here from the target list itself: an affine fit of (x, y) on tangent-plane
offsets from the cell's own rows (>= 4 rows). A cell with fewer rows takes the linear part of the fitted cell of the same
field nearest in cell index and only its offset from its own rows; that offset is then compared with the one the donor
predicts for a regular grid (step 4800 px), which would fail by thousands of pixels for a donor on the other grid.
A galaxy "lies in a searched cell" if it projects into that cell's target zone (H + 5 < x, y < NX - H - 5, as in
o3_targets.py); galaxies listed under any field are tested. Areas are unions of the full 5000 x 5000 px cell images on a
3 arcsec raster, with sky covered by two fields counted once.

Limits. The projection says a galaxy is inside the zone, not that its catalogue row in that cell passed the per-cell cuts
(colour match, star distance, extendedness there). So the geometric count is an upper estimate. o3/colourloss.txt counts
the rows that did pass in the 936 searched cells; rows minus scored galaxies minus every possible repeat is the lower bound.

Usage (from the folder holding o3/): python -I o3_dedup_audit.py   -> o3/dedup_audit.txt, o3/dedup_audit_fields.csv
"""
import math, re
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
NX, H, STEPPX = 5000, 107, 4800
LO, HI = H + 5, NX - H - 5
T = pd.read_csv("o3/targets.csv", usecols=["x", "y", "ra", "dec", "m158", "cell", "k", "red"]).astype({"k": str})
T["field"] = T.cell.str.split("x").str[0]
P2, P3 = set(pd.read_csv("o3/cells_pick.csv").cell), set(pd.read_csv("o3/cells_pick3.csv").cell)
S = P2 | P3
assert not (P2 & P3) and T.k.is_unique
out = []
def say(s): out.append(s); print(s)
def xyz(ra, dec): a, b = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float)); return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]
def sep(u, v): return np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(u - v, axis=-1) / 2, 0, 1)))
def tan(ra, dec, ra0, dec0):
    a, d, a0, d0 = np.radians(ra), np.radians(dec), math.radians(ra0), math.radians(dec0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600, np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600
def untan(xi, eta, ra0, dec0):
    x, y = np.radians(xi / 3600), np.radians(eta / 3600); d0, a0 = math.radians(dec0), math.radians(ra0)
    rho = np.hypot(x, y); cth = np.arctan(rho); sc, cc = np.sin(cth), np.cos(cth); rho = np.where(rho == 0, 1e-12, rho)
    dec = np.arcsin(cc * math.sin(d0) + y * sc * math.cos(d0) / rho); ra = a0 + np.arctan2(x * sc, rho * math.cos(d0) * cc - y * math.sin(d0) * sc)
    return np.degrees(ra) % 360, np.degrees(dec)
U = xyz(T.ra, T.dec)

# ---- per-cell affine maps; one tangent point per field ----
FC, FR = {}, {}
T["xi"], T["eta"] = 0.0, 0.0
for f, g in T.groupby("field"):
    c0 = U[g.index].mean(axis=0); c0 /= np.linalg.norm(c0); FC[f] = (math.degrees(math.atan2(c0[1], c0[0])) % 360, math.degrees(math.asin(c0[2])))
    FR[f] = float(sep(U[g.index], c0).max())
    xi, eta = tan(g.ra.values, g.dec.values, *FC[f]); T.loc[g.index, "xi"] = xi; T.loc[g.index, "eta"] = eta
IX = {c: tuple(int(v) for v in re.match(r".*x(\d+)y(\d+)$", c).groups()) for c in set(T.cell) | S}
M, RES = {}, {}
for c, g in T.groupby("cell"):
    if len(g) < 4: continue
    A = np.c_[g.xi, g.eta, np.ones(len(g))]
    cx, *_ = np.linalg.lstsq(A, g.x.values, rcond=None); cy, *_ = np.linalg.lstsq(A, g.y.values, rcond=None)
    M[c] = (cx, cy); RES[c] = float(np.hypot(A @ cx - g.x.values, A @ cy - g.y.values).max())
fitted = set(M)
def grid_miss(c, k):   # offset of c predicted from cell k on a regular grid, minus c's own offset (px)
    d = np.array([IX[c][0] - IX[k][0], IX[c][1] - IX[k][1]], float) * STEPPX
    return float(np.hypot(M[k][0][2] - d[0] - M[c][0][2], M[k][1][2] - d[1] - M[c][1][2]))
fallback = []
for c in sorted(S - fitted):
    g = T[T.cell == c]; f = c.split("x")[0]; best = None
    for k in [k for k in fitted if k.startswith(f + "x")]:
        cx, cy = M[k]; ox = float(np.mean(g.x.values - (g.xi.values * cx[0] + g.eta.values * cx[1]))); oy = float(np.mean(g.y.values - (g.xi.values * cy[0] + g.eta.values * cy[1])))
        r = float(np.hypot(g.xi.values * cx[0] + g.eta.values * cx[1] + ox - g.x.values, g.xi.values * cy[0] + g.eta.values * cy[1] + oy - g.y.values).max())
        d = abs(IX[k][0] - IX[c][0]) + abs(IX[k][1] - IX[c][1]); pm = float(np.hypot(cx[2] - (IX[c][0] - IX[k][0]) * STEPPX - ox, cy[2] - (IX[c][1] - IX[k][1]) * STEPPX - oy))
        key = (pm > 50, d, r)
        if best is None or key < best[0]: best = (key, np.r_[cx[:2], ox], np.r_[cy[:2], oy], k, pm, r, d)
    M[c] = (best[1], best[2]); RES[c] = best[5]; fallback.append((c, len(g), best[6], best[4], best[5]))
assert S <= set(M)
# calibration of the grid test on fitted searched cells: nearest fitted same-field neighbour in index
cal = []
byf = {}
for k in fitted: byf.setdefault(k.split("x")[0], []).append(k)
for c in sorted(S & fitted):
    nb = [(abs(IX[k][0] - IX[c][0]) + abs(IX[k][1] - IX[c][1]), k) for k in byf[c.split("x")[0]] if k != c]
    gm = [grid_miss(c, k) for d, k in nb if d <= 2]
    if gm: cal.append(min(gm))
PIXS = float(np.median([1 / math.sqrt(abs(M[c][0][0] * M[c][1][1] - M[c][0][1] * M[c][1][0])) for c in S]))
say(f"searched cells {len(S)} (round 2 {len(P2)}, round 3 {len(P3)}); maps fitted from >= 4 own rows: {len(S & fitted)}; linear part borrowed: {len(fallback)}")
say(f"fit residuals over searched cells (px): median {np.median([RES[c] for c in S]):.2f}, max {max(RES[c] for c in S):.2f}; pixel scale from the fits: median {PIXS:.4f} arcsec/px")
say(f"grid test (offset predicted by the best-agreeing fitted cell within 2 index steps, minus own offset, px): fitted cells with such a neighbour on their own grid {sum(v < 50 for v in cal)} of {len(S & fitted)}, largest {max(v for v in cal if v < 50):.1f}; "
    f"borrowed cells n {len(fallback)}, donor within {max(f[2] for f in fallback)} cells, median {np.median([f[3] for f in fallback]):.1f}, max {max(f[3] for f in fallback):.1f}")

# ---- 1. galaxies inside searched target zones (all fields tested against each searched cell) ----
tree = cKDTree(U); inz = {}; kk = T.k.values; fld = T.field.values; xfield_pairs = 0
for f in sorted({c.split("x")[0] for c in S}):
    j = np.array(tree.query_ball_point(xyz([FC[f][0]], [FC[f][1]])[0], 2 * math.sin(math.radians(FR[f] + 0.3) / 2)))
    xi, eta = tan(T.ra.values[j], T.dec.values[j], *FC[f])
    for c in [c for c in S if c.startswith(f + "x")]:
        cx, cy = M[c]; x = xi * cx[0] + eta * cx[1] + cx[2]; y = xi * cy[0] + eta * cy[1] + cy[2]
        hit = j[(x > LO) & (x < HI) & (y > LO) & (y < HI)]; xfield_pairs += int((fld[hit] != f).sum())
        for k in kk[hit]: inz.setdefault(k, []).append(c)
T["n_zone"] = T.k.map(lambda k: len(inz.get(k, ())))
T["own"] = [int(c in inz.get(k, ())) for c, k in zip(T.cell, T.k)]
scored = T[T.cell.isin(S)]
say(f"scored galaxies {len(scored)}; placed inside their own cell's zone by the fitted map: {int(scored.own.sum())}")
say(f"(galaxy, searched zone) pairs where the galaxy is listed under another field: {xfield_pairs}")
uns = T[~T.cell.isin(S) & (T.n_zone > 0)]
dd, _ = cKDTree(U[scored.index]).query(U[uns.index]); twin = np.degrees(2 * np.arcsin(dd / 2)) * 3600 < 1.0
net, tw = uns[~twin], uns[twin]
say(f"unscored list galaxies inside >= 1 searched target zone: {len(uns)}; with a scored galaxy within 1 arcsec (same object, two keys): {len(tw)}; net never scored: {len(net)}")
say(f"UPPER estimate (geometry): {len(net)} / ({len(net)} + {len(scored)}) = {100 * len(net) / (len(net) + len(scored)):.1f}% of eligible galaxies in searched cells never scored")
rows_cat = int(re.search(r"with an F087 match < 3 px \(kept\): (\d+)", open("o3/colourloss.txt", encoding="utf-8").read()).group(1))
removed = rows_cat - len(scored); rep_sc = int((scored.n_zone - scored.own).sum()); rep_net = int((net.n_zone - 1).sum()); rep_tw = int(tw.n_zone.sum())
low_n = removed - rep_sc - rep_net - rep_tw
say(f"catalogue rows passing every cut in the searched cells (o3/colourloss.txt): {rows_cat}; rows removed by the de-duplication: {removed}")
say(f"most rows that can be repeats: scored galaxies in a further searched zone {rep_sc}; never-scored galaxies in a second searched zone {rep_net}; two-key objects {rep_tw}")
say(f"LOWER bound: {removed} - {rep_sc} - {rep_net} - {rep_tw} = {low_n} galaxies never scored = {100 * low_n / (low_n + len(scored)):.1f}%")
say(f"ceiling if every removed row were a separate galaxy: {removed} / {rows_cat} = {100 * removed / rows_cat:.1f}%")
say(f"net never scored: median F158 {net.m158.median():.2f} (scored {scored.m158.median():.2f}); red {int(net.red.sum())} of {len(net)} (scored {int(scored.red.sum())} of {len(scored)}); "
    f"fields with any {net.n_zone.groupby([inz[k][0].split('x')[0] for k in net.k]).size().shape[0]} of {scored.field.nunique()}")

# ---- 2. union areas on a 3 arcsec raster per field; sky already covered by an earlier field is removed ----
STEP = 3.0; px = (STEP / 3600) ** 2
def inside(c, ra, dec):
    xi, eta = tan(ra, dec, *FC[c.split("x")[0]]); cx, cy = M[c]
    x = xi * cx[0] + eta * cx[1] + cx[2]; y = xi * cy[0] + eta * cy[1] + cy[2]
    return (x >= 0) & (x < NX) & (y >= 0) & (y < NX)
def corners(c):
    cx, cy = M[c]; A = np.array([[cx[0], cx[1]], [cy[0], cy[1]]]); b = np.array([cx[2], cy[2]])
    return np.array([np.linalg.solve(A, np.array(p, float) - b) for p in ((0, 0), (NX, 0), (NX, NX), (0, NX))])
net_field = pd.Series([inz[k][0].split("x")[0] for k in net.k]).value_counts()
rowsF, tot, done = [], dict(all=0.0, r2=0.0, r3=0.0, both=0.0, cells=0.0, xfield=0.0), []
for f in sorted({c.split("x")[0] for c in S}):
    cs = [c for c in S if c.startswith(f + "x")]; CR = {c: corners(c) for c in cs}
    allc = np.vstack(list(CR.values())); gx = np.arange(allc[:, 0].min(), allc[:, 0].max() + STEP, STEP); gy = np.arange(allc[:, 1].min(), allc[:, 1].max() + STEP, STEP)
    XI, ETA = np.meshgrid(gx + STEP / 2, gy + STEP / 2); m2 = np.zeros(XI.shape, bool); m3 = np.zeros(XI.shape, bool)
    for c in cs:
        cx, cy = M[c]; q = CR[c]; j0, j1 = np.searchsorted(gx, [q[:, 0].min() - STEP, q[:, 0].max() + STEP]); i0, i1 = np.searchsorted(gy, [q[:, 1].min() - STEP, q[:, 1].max() + STEP])
        j0, i0 = max(j0 - 1, 0), max(i0 - 1, 0); sx, se = XI[i0:i1, j0:j1], ETA[i0:i1, j0:j1]
        x = sx * cx[0] + se * cx[1] + cx[2]; y = sx * cy[0] + se * cy[1] + cy[2]
        (m2 if c in P2 else m3)[i0:i1, j0:j1] |= (x >= 0) & (x < NX) & (y >= 0) & (y < NX)
    u = m2 | m3; x2 = np.zeros(XI.shape, bool); x3 = np.zeros(XI.shape, bool)
    c0 = xyz([FC[f][0]], [FC[f][1]])[0]
    near = [g for g in done if float(sep(c0, xyz([FC[g][0]], [FC[g][1]])[0])) < FR[f] + FR[g] + 0.3]
    if near:
        ii, jj = np.where(u); ra, dec = untan(XI[ii, jj], ETA[ii, jj], *FC[f]); h2 = np.zeros(len(ii), bool); h3 = np.zeros(len(ii), bool)
        for g in near:
            for c in [c for c in S if c.startswith(g + "x")]:
                if c in P2: h2 |= inside(c, ra, dec)
                else: h3 |= inside(c, ra, dec)
        x2[ii, jj] = h2; x3[ii, jj] = h3
    a = dict(all=(u & ~(x2 | x3)).sum() * px, r2=(m2 & ~x2).sum() * px, r3=(m3 & ~x3).sum() * px, cells=len(cs) * (NX * PIXS / 3600) ** 2, xfield=(u & (x2 | x3)).sum() * px)
    a["both"] = a["r2"] + a["r3"] - a["all"]
    for k in tot: tot[k] += a[k]
    rowsF.append(dict(field=f, cells=len(cs), cells_r2=len([c for c in cs if c in P2]), cells_r3=len([c for c in cs if c in P3]), sum_cell_area_deg2=round(a["cells"], 4),
                      union_in_field_deg2=round(u.sum() * px, 4), union_deg2=round(a["all"], 4), union_r2_deg2=round(a["r2"], 4), union_r3_deg2=round(a["r3"], 4),
                      scored=int((scored.field == f).sum()), never_scored=int(net_field.get(f, 0))))
    done.append(f)
F = pd.DataFrame(rowsF); F.to_csv("o3/dedup_audit_fields.csv", index=False, lineterminator="\n")
say(f"nominal area, cells x cell area at {PIXS:.4f} arcsec/px: {tot['cells']:.3f} deg2 (round 2 {len(P2) * (NX * PIXS / 3600) ** 2:.3f}, round 3 {len(P3) * (NX * PIXS / 3600) ** 2:.3f})")
say(f"union of all searched cells: {tot['all']:.3f} deg2 (sky covered from two fields, counted once: {tot['xfield']:.3f} deg2)")
say(f"union of round-2 cells {tot['r2']:.3f} deg2; union of round-3 cells {tot['r3']:.3f} deg2; in both {tot['r2'] + tot['r3'] - tot['all']:.3f} deg2; round 3 adds {tot['all'] - tot['r2']:.3f} deg2 to round 2")
say(f"per-field table: o3/dedup_audit_fields.csv ({len(F)} fields; never-scored galaxies are listed under the field of the searched cell that holds them); "
    f"column sums: scored {int(F.scored.sum())}, never scored {int(F.never_scored.sum())}, union {F.union_deg2.sum():.3f}")

# ---- 3. three published positions: searched cells whose image holds them, and the nearest list galaxy ----
say("published positions (searched cells whose image holds the position; nearest list galaxy):")
for name, ra, dec in (("J162850+750754 (roman-j162850-750754)", 247.208523, 75.131826), ("1020_A (roman-wfi-lens-candidates-hendrik)", 141.13832, 26.75652),
                      ("Jacobs+2019 table 5", 329.0754583, -47.9528806)):
    p = xyz([ra], [dec])[0]
    hold = sorted((c, "round 2" if c in P2 else "round 3") for c in S if float(sep(p, xyz([FC[c.split("x")[0]][0]], [FC[c.split("x")[0]][1]])[0])) < FR[c.split("x")[0]] + 0.3
                  and bool(inside(c, np.array([ra]), np.array([dec]))[0]))
    d = sep(U, p) * 3600; j = int(np.argmin(d)); r = T.iloc[j]
    say(f"  {name}: {hold}; nearest list galaxy {r.k} at {d[j]:.2f} arcsec, assigned to {r.cell} ({'searched' if r.cell in S else 'not searched'}), F158 {r.m158:.2f}")
# ---- 4. handedness of w172's cell and of the cell whose orientation the w172 re-vet borrowed ----
for c in ("248p76x51y44", "248p76x42y47"):
    cx, cy = M[c]; say(f"orientation {c}: dx/dEast {cx[0] * 0.055:+.3f}, dx/dNorth {cx[1] * 0.055:+.3f}, dy/dEast {cy[0] * 0.055:+.3f}, dy/dNorth {cy[1] * 0.055:+.3f} "
                       f"(px per 0.055 arcsec) -> north is +y, east is {'+x (mirrored)' if cx[0] > 0 else '-x (east left with y up)'}")
open("o3/dedup_audit.txt", "w", encoding="utf-8", newline="\n").write("\n".join(out) + "\n")

"""High-motion branch (eu/PLAN.md): velocity-space vote linking each Roman point source to Euclid detections from
separate epochs. For Roman object R (position pR at tR) and Euclid detection k (pk at tk), dt = tR - tk > 0;
an anchor detection j implies v = (pR - pj)/dtj; inliers are detections k (one per Euclid stack) with
|pk - (pR - v dtk)| < tol. Best anchor = most inlier stacks; v refined by least squares (Roman + inliers), recounted.
Control: --shift dx dy (arcsec) moves every Roman position before the search (chance-alignment test).
Usage: python -I eu_hpm.py <caldir> <out.parquet> [vmax_arcsec_yr=3] [tol=0.12] [shiftx=0] [shifty=0]"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree

cd, outf = sys.argv[1], sys.argv[2]
vmax = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0
tol = float(sys.argv[4]) if len(sys.argv) > 4 else 0.12
shx = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
shy = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
YR = 365.25
RO = pd.read_parquet(os.path.join(cd, "rom_objects.parquet"))
E = pd.read_parquet(os.path.join(cd, "euc_det.parquet"))
E = E[(E.det_quality_flag == 0)].reset_index(drop=True)
stk = E["stack"].astype("category").cat.codes.values
ex, ey, et = E.xa.values, E.ya.values, E.t.values
win = np.floor((et - et.min()) / 30.0).astype(int)  # 30-day windows (Amendment 1: count windows, not stacks)
tree = cKDTree(np.c_[ex, ey])
# Euclid coverage map (20" cells with detections in >= 10 stacks) to skip Roman objects outside / at the edge
cell = 20.0
H = pd.DataFrame({"i": np.floor(ex / cell).astype(int), "j": np.floor(ey / cell).astype(int), "s": stk}).drop_duplicates()
cov = H.groupby(["i", "j"]).size(); cov = set(cov[cov >= 10].index)
def covered(x, y):
    i, j = int(np.floor(x / cell)), int(np.floor(y / cell))
    return all((i + a, j + b) in cov for a in (-1, 0, 1) for b in (-1, 0, 1))

S = RO[(RO.rext < 0.5) & (RO.rn >= 5) & (RO.rnights >= 2)].copy()
S["rx"] += shx; S["ry"] += shy
rows = []
tmin = et.min()
for rid, r in zip(S.index, S.itertuples()):
    if not covered(r.rx, r.ry): continue
    rad = vmax * (r.rt - tmin) / YR + 0.3
    k = np.array(tree.query_ball_point([r.rx, r.ry], rad))
    if len(k) < 5: continue
    dt = (r.rt - et[k]) / YR
    vx = (r.rx - ex[k]) / dt; vy = (r.ry - ey[k]) / dt
    okv = np.hypot(vx, vy) <= vmax
    k, dt, vx, vy = k[okv], dt[okv], vx[okv], vy[okv]
    if len(k) < 5: continue
    # residual of every k under every anchor's velocity: |pk - (pR - v_j dt_k)|
    px = r.rx - vx[:, None] * dt[None, :]; py = r.ry - vy[:, None] * dt[None, :]
    res = np.hypot(ex[k][None, :] - px, ey[k][None, :] - py)
    inl = res < tol
    sk = stk[k]
    onehot = np.zeros((len(k), win.max() + 1), np.int32); onehot[np.arange(len(k)), win[k]] = 1
    nst = ((inl.astype(np.int32) @ onehot) > 0).sum(1) * 1000 + inl.sum(1)  # distinct windows first, then detections
    a = int(np.argmax(nst))
    if nst[a] // 1000 < 3: continue
    sel = inl[a]
    # one detection per stack (closest), then LSQ through Roman + inliers
    cand = pd.DataFrame({"k": k[sel], "s": sk[sel], "res": res[a, sel], "dt": dt[sel]}).sort_values("res").drop_duplicates("s")
    for _ in range(2):
        t = np.r_[0.0, -cand.dt.values]; X = np.r_[r.rx, ex[cand.k]]; Y = np.r_[r.ry, ey[cand.k]]
        w = np.r_[25.0, np.ones(len(cand))]  # Roman mean position weighted ~5x tighter than a single Euclid epoch
        A = np.c_[np.ones_like(t), t]
        bx = np.linalg.lstsq(A * np.sqrt(w)[:, None], X * np.sqrt(w), rcond=None)[0]
        by = np.linalg.lstsq(A * np.sqrt(w)[:, None], Y * np.sqrt(w), rcond=None)[0]
        rr = np.hypot(ex[k] - (bx[0] - bx[1] * dt), ey[k] - (by[0] - by[1] * dt))
        cand = pd.DataFrame({"k": k[rr < tol], "s": sk[rr < tol], "res": rr[rr < tol], "dt": dt[rr < tol]}).sort_values("res").drop_duplicates("s")
        if len(cand) < 4: break
    if len(cand) < 4: continue
    e = E.iloc[cand.k.values]
    span = (e.t.max() - e.t.min()) / YR; nwin = len(np.unique(win[cand.k.values]))
    te = (e.t.values - e.t.mean()) / YR
    vEx = np.polyfit(te, e.xa.values, 1)[0] if span > 0.2 else np.nan; vEy = np.polyfit(te, e.ya.values, 1)[0] if span > 0.2 else np.nan
    rows.append(dict(rid=rid, rx=r.rx, ry=r.ry, rt=r.rt, vx=bx[1], vy=by[1], v=np.hypot(bx[1], by[1]), n_stacks=len(cand),
                     n_win=nwin, span_yr=span, vEx=vEx, vEy=vEy, dvE=max(abs(vEx - bx[1]), abs(vEy - by[1])), dispE=np.hypot(vEx, vEy) * span,
                     n_cone=len(k), res_rms=float(np.sqrt(np.mean(cand.res ** 2))), t_first=float(e.t.min()), t_last=float(e.t.max()),
                     n_deep=int(e.deep.sum()), visfrac=float(e.vis_det.mean()), mvis=float(e.mvis.median()), mj=float(e.mj.median()),
                     mh=float(e.mh.median()), plp=float(e.point_like_prob.median()), roman_sep_to_first=float(np.hypot(*(np.r_[r.rx, r.ry] - np.r_[e.xa.values[np.argmin(e.t.values)], e.ya.values[np.argmin(e.t.values)]]))),
                     m_f062=r.m_f062, m_f146=r.m_f146, m_f184=r.m_f184, rn=r.rn, rnights=r.rnights, rnn=r.rnn))
O = pd.DataFrame(rows)
O.to_parquet(outf, index=False)
print(f"searched {len(S)} Roman point-like objects (shift {shx},{shy}); tracks with >=4 Euclid stacks: {len(O)}")
if len(O):
    for vlo in (0.0, 0.05, 0.1, 0.2, 0.5):
        s = O[O.v >= vlo]
        q = s[(s.n_win >= 4) & (s.span_yr >= 1.0) & (s.dvE < 0.1) & (s.dispE >= 0.3)]
        print(f"  v >= {vlo:.2f}\"/yr: {len(s)} tracks; passing Amendment-1 criteria: {len(q)} (n_win>=6: {(q.n_win >= 6).sum()})")

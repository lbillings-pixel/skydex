"""Stage 3: join block tracklets into objects with the midpoint rule, then refit each object.

m = x_B - x_A - (v_A + v_B)/2 * dt  is ~0 for one body under constant acceleration. In the strong
sample real pairs sit at |m| < 1" and nothing else lies below 5", so |m| < 1" is the join rule
(0.5" when one side is a weak tracklet). Acceptance of "strong" tracklets was fixed from the
time-shuffled control: rms <= 0.20" and (rate >= 3"/h: n >= 8, fill >= 0.5; rate < 3"/h: n >= 10, fill >= 0.7).
"""
import sys
import numpy as np, pandas as pd
prefix = sys.argv[1] if len(sys.argv) > 1 else "k/real"
T = pd.read_parquet(prefix + "_tracklets.parquet").reset_index(drop=True)
M = pd.read_parquet(prefix + "_members.parquet")
T["fill"] = T.n / (T.span / 0.0866 + 1)
T["strong"] = (T.rms <= 0.20) & (((T.speed >= 3) & (T.n >= 8) & (T.fill >= 0.5)) | ((T.speed < 3) & (T.n >= 10) & (T.fill >= 0.7)))
T["weak"] = ~T.strong & (T.n >= 5) & (T.rms <= 0.30)
n = len(T)
parent = list(range(n))
def find(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]; i = parent[i]
    return i
dt = T.tm.values[None, :] - T.tm.values[:, None]
mx = T.x0.values[None, :] - T.x0.values[:, None] - 0.5 * (T.vx.values[:, None] + T.vx.values[None, :]) * dt
my = T.y0.values[None, :] - T.y0.values[:, None] - 0.5 * (T.vy.values[:, None] + T.vy.values[None, :]) * dt
m = np.hypot(mx, my)
dv = np.hypot(T.vx.values[None, :] - T.vx.values[:, None], T.vy.values[None, :] - T.vy.values[:, None])
s = T.strong.values; w = T.weak.values
ss = s[:, None] & s[None, :] & (m < 1.0) & (dv < 1.5) & (np.abs(dt) > 0.05)
sw = ((s[:, None] & w[None, :]) | (w[:, None] & s[None, :])) & (m < 0.5) & (dv < 1.0) & (np.abs(dt) > 0.3)
amb = 0
for i, j in zip(*np.where(np.triu(ss | sw, 1))):
    parent[find(i)] = find(j)
T["obj"] = [find(i) for i in range(n)]
keep = T.groupby("obj").strong.transform("any")
T = T[keep].copy()
# ambiguity: a strong tracklet with two partners in the same other block
for i in np.where(s)[0]:
    for b in (0, 1, 2):
        if b != T.block.get(i, -1) and ((ss[i] | sw[i]) & (pd.read_parquet(prefix + "_tracklets.parquet").block.values == b)).sum() > 1:
            amb += 1
objs, mem_out = [], []
for k, (o, g) in enumerate(sorted(T.groupby("obj"), key=lambda kv: kv[1].tm.min())):
    mm = M[M.tid.isin(g.tid)].drop_duplicates(["iexp", "det", "x_centroid", "y_centroid"]).sort_values("t_h")
    t = mm.t_h.values; tm = t.mean(); span = t.max() - t.min()
    deg = 1 if span < 1.5 else (2 if span < 9 else 3)
    A = np.vstack([(t - tm) ** p for p in range(deg + 1)]).T
    cx = np.linalg.lstsq(A, mm.x.values, rcond=None)[0]; cy = np.linalg.lstsq(A, mm.y.values, rcond=None)[0]
    res = np.hypot(mm.x.values - A @ cx, mm.y.values - A @ cy)
    oid = f"K{k + 1:04d}"
    f = {fl: mm[mm.filt == fl] for fl in ("f146", "f106", "f158")}
    mag = {fl: (31.4 - 2.5 * np.log10(np.median(d.kron_flux[d.kron_flux > 0])) if (d.kron_flux > 0).sum() else np.nan) for fl, d in f.items()}
    objs.append(dict(oid=oid, n=len(mm), nblocks=g.block.nunique(), blocks="".join(str(b) for b in sorted(g.block.unique())), ntrk=len(g),
                     t_first=t.min(), t_last=t.max(), span=span, tm=tm, x0=cx[0], y0=cy[0], vx=cx[1], vy=cy[1],
                     rate=float(np.hypot(cx[1], cy[1])), pa=float(np.degrees(np.arctan2(cx[1], cy[1])) % 360),
                     rms=float(np.sqrt((res ** 2).mean())), maxres=float(res.max()), deg=deg,
                     ra_first=mm.ra_centroid.iloc[0], dec_first=mm.dec_centroid.iloc[0], ra_last=mm.ra_centroid.iloc[-1], dec_last=mm.dec_centroid.iloc[-1],
                     mag_f146=mag["f146"], mag_f106=mag["f106"], mag_f158=mag["f158"], n_f146=len(f["f146"]), n_f106=len(f["f106"]), n_f158=len(f["f158"]),
                     ell=float(mm.ellipticity.median()), dets=",".join(str(d) for d in sorted(mm.det.unique()))))
    mem_out.append(mm.assign(oid=oid, res=res))
Ob = pd.DataFrame(objs); Ob.to_parquet(prefix + "_objects.parquet"); pd.concat(mem_out).to_parquet(prefix + "_object_members.parquet")
pd.set_option("display.width", 250)
print("objects", len(Ob), "| strong tracklets", int(s.sum()), "| ambiguous joins", amb)
print("by blocks seen:", Ob.blocks.value_counts().to_dict())
print("n detections quantiles", Ob.n.quantile([0, .1, .5, .9, 1]).to_dict(), "| span h", Ob.span.quantile([0, .1, .5, .9, 1]).round(2).to_dict())
print("rate quantiles", Ob.rate.quantile([0, .05, .5, .95, 1]).round(2).to_dict(), "| rms", Ob.rms.quantile([.5, .9, 1]).round(3).to_dict())
print("PA hist (45 deg bins from N through E):", np.histogram(Ob.pa, np.arange(0, 361, 45))[0].tolist())
print("F146 mag hist 20..28:", np.histogram(Ob.mag_f146.dropna(), np.arange(20, 28.5, 1))[0].tolist(), "| F158:", np.histogram(Ob.mag_f158.dropna(), np.arange(20, 28.5, 1))[0].tolist())
print("slowest:"); print(Ob.nsmallest(8, "rate")[["oid", "n", "blocks", "span", "rate", "pa", "rms", "mag_f146", "mag_f106", "mag_f158"]].round(2).to_string())
print("fastest:"); print(Ob.nlargest(6, "rate")[["oid", "n", "blocks", "span", "rate", "pa", "rms", "mag_f146", "mag_f106", "mag_f158"]].round(2).to_string())
print("off-stream (PA outside 30..150):"); print(Ob[(Ob.pa < 30) | (Ob.pa > 150)][["oid", "n", "blocks", "span", "rate", "pa", "rms", "mag_f146", "mag_f106", "mag_f158", "dets"]].round(2).to_string())

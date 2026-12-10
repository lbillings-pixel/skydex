"""w175, added after the decision rule (descriptive only, not one of tests 1-4): ridge radius against azimuth on the
elliptical-model residual of tests 1-2 (same centring, background, exclusion mask and model as w175_model.py).
Per 10-deg azimuth bin over r = 0.8-2.6": radius of the peak of the summed F158+F106+F087 residual (smoothed 1.5 px)
and its S/N. Usage: python -I w175_ridge.py <stamps.npz> <key> <regions.npz>"""
import sys, numpy as np
from scipy import ndimage as nd
PIX = 0.056; Z = np.nan_to_num(np.load(sys.argv[1])[sys.argv[2]]).astype(float); G = np.load(sys.argv[3]); n = Z.shape[0]; c = n // 2
yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * PIX; ang = np.degrees(np.arctan2(yy - c, xx - c))
shift = tuple(G["shift"]); cube = np.dstack([nd.shift(Z[..., i], shift, order=1) for i in range(3)])
cube -= np.array([np.median(cube[..., i][rr > 4.0]) for i in range(3)])
mad = lambda a: 1.4826 * np.median(np.abs(a - np.median(a)))
q, pa, excl = float(G["q"]), float(G["pa"]), G["excl"]
u = (xx - c) * np.cos(pa) + (yy - c) * np.sin(pa); v = -(xx - c) * np.sin(pa) + (yy - c) * np.cos(pa); re = np.hypot(u, v / q) * PIX
def model(img, ex):
    rb = np.round(re / PIX).astype(int); ok = ~ex
    prof = np.array([np.median(img[(rb == b) & ok]) if ((rb == b) & ok).sum() > 5 else np.nan for b in range(rb.max() + 1)])
    prof = np.where(np.isfinite(prof), prof, np.interp(np.arange(len(prof)), np.flatnonzero(np.isfinite(prof)), prof[np.isfinite(prof)])); return prof[rb]
R = cube - np.dstack([model(cube[..., i], excl) for i in range(3)]); Rs = nd.gaussian_filter(R.sum(axis=2), 1.5); sig = mad(Rs[rr > 4.0])
others = G["others"]; rows = []
print("azimuth bin (array frame) | ridge r (\") | peak S/N | in wide mask")
for a0 in range(-180, 180, 10):
    b = (ang >= a0) & (ang < a0 + 10) & (rr > 0.8) & (rr < 2.6) & ~others
    rb = np.round(rr[b] / 0.05).astype(int); vals = Rs[b]
    prof = np.array([vals[rb == k].mean() if (rb == k).sum() >= 2 else -np.inf for k in range(rb.min(), rb.max() + 1)])
    k = int(np.argmax(prof)); r_pk, sn = (rb.min() + k) * 0.05, prof[k] / sig; inw = bool((b & G["wide"]).any())
    rows.append((a0, r_pk, sn, inw)); print(f"   {a0:+4d}..{a0 + 10:+4d} | {r_pk:4.2f} | {sn:5.1f} | {'*' if inw else ''}")
A = np.array([(a, r) for a, r, s, _ in rows if s > 3]); 
segs, cur = [], []
for a, r, s, _ in rows:
    if s > 3: cur.append((a, r))
    elif cur: segs.append(cur); cur = []
if cur:
    if segs and segs[0][0][0] == -180: segs[0] = cur + segs[0]
    else: segs.append(cur)
for sgm in segs:
    rs = np.array([r for _, r in sgm])
    print(f"contiguous run with peak S/N > 3: bins {sgm[0][0]:+d}..{sgm[-1][0] + 10:+d} deg ({10 * len(sgm)} deg), ridge r {rs.min():.2f}-{rs.max():.2f}\" (median {np.median(rs):.2f})")

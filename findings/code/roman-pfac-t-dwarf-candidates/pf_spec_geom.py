"""Trace geometry from bright stars in one spectral detector-exposure (pilot; pf/PLAN.md "SPECTRA").
Dispersion runs along detector +-y with a small tilt (binned overview and first strips, 2026-12-11). For each bright
star (pf/sources.parquet, projected with the exposure's imaging gwcs to its undispersed position x0, y0) this takes a
strip x0 +- 45 px, y0 - YLO .. y0 + YHI, removes a sigma-clipped per-row background, and fits the trace as a straight
line x = x0 + a + b (y - y0) by iterated flux-weighted centroids in a 9-px window (start: a = A0, b = B0; the strip is centred on x0 + A0). Along the
fitted line it sums a 7-px aperture and finds the trace ends where the smoothed profile crosses FRAC of its plateau
(the 90th percentile). A star counts if its centroids are clean (scatter <= 1.5 px) and no catalogue source within
2.5 mag of it has a predicted trace overlapping its own.
Usage: python -I pf_spec_geom.py <npz> <wcs.asdf> <out_prefix> [maglim=18] [A0=-17] [B0=0.02] [YLO=400] [YHI=1300] [FRAC=0.5]"""
import sys, warnings
warnings.filterwarnings("ignore")
import asdf
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

npz, wf, out = sys.argv[1:4]
arg = lambda i, dflt: float(sys.argv[i]) if len(sys.argv) > i else dflt
maglim, A0, B0, YLO, YHI, FRAC = arg(4, 18), arg(5, -17), arg(6, 0.02), int(arg(7, 400)), int(arg(8, 1300)), arg(9, 0.5)
HW = 45
D = np.load(npz)
d = D["data"].astype(float)
d[(D["dq"] & 1) != 0] = np.nan  # DO_NOT_USE
with asdf.open(wf) as af:
    w = af.tree["roman"]["wcs_l2"]
S = pd.read_parquet("pf/sources.parquet", columns=["ra", "dec", "m_f106", "m_f129", "m_f158", "m_f184", "r50_158"])
ra0, de0 = w(2044, 2044)
S = S[(abs(S.dec - de0) < 0.4) & (abs((S.ra - ra0) * np.cos(np.radians(de0))) < 0.4)].copy()
S["x"], S["y"] = w.invert(S.ra.values, S.dec.values, with_bounding_box=False)
S = S[(S.x > -2000) & (S.x < 6100) & (S.y > -2000) & (S.y < 6100)].reset_index(drop=True)
cand = S[(S.m_f129 < maglim) & (S.x > HW + 2) & (S.x < 4087 - HW - 2) & (S.y > YLO) & (S.y < 4087 - 200)].sort_values("m_f129")


def bgsub(st):
    out_ = np.empty_like(st)
    for i, row in enumerate(st):
        v = row[np.isfinite(row)]
        if len(v) < 10:
            out_[i] = np.nan; continue
        m = np.median(v)
        for _ in range(3):
            s = 1.4826 * np.median(abs(v - m)); v = v[abs(v - m) < 3 * s + 1e-9]; m = np.median(v)
        out_[i] = row - m
    return out_


rows, strips = [], []
for r in cand.itertuples():
    # overlap with another source's trace: same column band (+-12 px after the tilt) and y ranges overlapping
    nb = S[(abs(S.x - r.x) < 30) & (S.y > r.y - YLO - YHI) & (S.y < r.y + YHI + YLO) & (S.m_f129 < r.m_f129 + 2.5)]
    nb = nb[~((abs(nb.x - r.x) < 0.5) & (abs(nb.y - r.y) < 0.5))]
    xi, yi = int(round(r.x)), int(round(r.y))
    y1, y2 = max(0, yi - YLO), min(4088, yi + YHI)
    xc = xi + int(round(A0))
    if xc - HW < 0 or xc + HW + 1 > 4088:
        continue
    st = bgsub(d[y1:y2, xc - HW:xc + HW + 1])
    yy = np.arange(y1, y2) - r.y
    cols = np.arange(-HW, HW + 1) + (xc - r.x)  # column offsets from the undispersed x0
    a, b = A0, B0
    for it in range(4):
        pred = a + b * yy
        cx = np.full(len(yy), np.nan); fl = np.zeros(len(yy))
        for i in range(len(yy)):
            m = abs(cols - pred[i]) <= 4
            v = st[i, m]
            if np.isfinite(v).sum() < 7: continue
            wv = np.clip(np.nan_to_num(v), 0, None); fl[i] = np.nansum(v)
            if wv.sum() > 0: cx[i] = (wv * cols[m]).sum() / wv.sum()
        sig = fl > 0.25 * np.nanpercentile(fl, 90)
        good = sig & np.isfinite(cx)
        if good.sum() < 100: break
        p = np.polyfit(yy[good], cx[good], 1)
        res = cx[good] - np.polyval(p, yy[good])
        keep = abs(res) < 3 * 1.4826 * np.median(abs(res)) + 0.3
        p = np.polyfit(yy[good][keep], cx[good][keep], 1)
        b, a = p
    if good.sum() < 100: continue
    scat = 1.4826 * np.median(abs(cx[good] - (a + b * yy[good])))
    # profile along the fitted trace (7-px aperture)
    prof = np.array([np.nansum(st[i, abs(cols - (a + b * yy[i])) <= 3]) for i in range(len(yy))])
    sm = uniform_filter1d(np.nan_to_num(prof), 9)
    pl = np.nanpercentile(sm, 90)
    on = np.where(sm > FRAC * pl)[0]
    seg_start, seg_end = yy[on.min()], yy[on.max()]
    clipped = bool(y1 + on.min() <= 2 or y1 + on.max() >= 4085 or on.min() == 0 or on.max() == len(yy) - 1)
    rows.append(dict(ra=r.ra, dec=r.dec, m_f106=r.m_f106, m_f184=r.m_f184, m_f129=round(r.m_f129, 2), m_f158=round(r.m_f158, 2), x0=round(r.x, 1), y0=round(r.y, 1),
                     a=round(a, 2), b=round(b, 5), scatter=round(scat, 2), y_start=round(seg_start, 1), y_end=round(seg_end, 1),
                     length=round(seg_end - seg_start, 1), n_overlap=len(nb), clipped=clipped))
    if len(strips) < 14:
        strips.append((r, st, yy, cols, a, b))
    if len(rows) >= 60:
        break
R = pd.DataFrame(rows)
R.to_csv(out + "_geom.csv", index=False)
print(R.to_string(index=False))
ok = R[(~R.clipped) & (R.scatter <= 1.5) & (R.n_overlap == 0)]
mad = lambda v: 1.4826 * np.median(abs(v - np.median(v)))
print(f"\nclean (unclipped, scatter <= 1.5 px, no overlapping trace within 2.5 mag): {len(ok)} stars")
for c in ["a", "b", "y_start", "y_end", "length"]:
    print(f"  {c}: median {ok[c].median():+.4f}  MAD {mad(ok[c]):.4f}")
fig, axs = plt.subplots(1, len(strips), figsize=(1.3 * len(strips), 9))
for ax, (r, st, yy, cols, a, b) in zip(np.atleast_1d(axs), strips):
    v = np.nanpercentile(st, 99.5)
    ax.imshow(st, origin="lower", cmap="gray", vmin=-0.05 * v, vmax=0.5 * v, aspect="auto", extent=[cols[0] - .5, cols[-1] + .5, yy[0], yy[-1]])
    ax.plot(a + b * yy, yy, "r-", lw=0.4, alpha=0.6); ax.axhline(0, color="c", lw=0.6)
    ax.set_title(f"{r.m_f129:.1f}", fontsize=7); ax.tick_params(labelsize=6)
fig.suptitle("bright-star strips: x = column offset from the undispersed position, y = offset from y0; red = fitted trace", fontsize=8)
fig.savefig(out + "_strips.png", dpi=90, bbox_inches="tight")

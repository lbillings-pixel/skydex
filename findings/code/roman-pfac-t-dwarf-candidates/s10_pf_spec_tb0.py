"""Starting value of the blue-edge row offset t_blue0 for pf_spec_field.py on a new detector (amendment S10; replaces
reading it off bright-star profile plots by eye, as was done for 311's SCA13/SCA15).
Per exposure: stars 15 <= F129 <= MAGLIM (pf/sources.parquet) projected with the gwcs, at least 320 px from the array
edges, no other source with F129 <= m + 2 within 15 px across (x) and 300 rows (y); trace column x0 + a0 + cx (x0 - 2044)
+ cy (y0 - 2044) refined to the peak of the column profile (median over rows y0 - 60 .. y0 + 60, +-6 px); 5-px column sum
along y0 - 300 .. y0 + 300 minus the median of the pixels 12-40 px either side; normalised by its 95th percentile.
t = -(y - y0) (the prism's blue end lies at larger y). Stacked median profile per exposure. The prism's blue end is faint
per row (the stack rises slowly to its peak), so the edge is the sharp onset: t_blue0 = first crossing of 10% of the 95th
percentile coming from t = -300, plus 2 rows (checked on 1084 SCA02 and 1088 SCA17, whose fitted models give the 50%
edge of the step); the 50%-of-peak crossings are printed too. A PNG of the stacked profiles is written.
Usage: python -I pf_spec_tb0.py <MAGLIM> <a0> <cx> <cy> <out.png> <npz:wcs> [<npz:wcs> ...]"""
import sys, os, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf

MAG, a0, cx, cy = map(float, sys.argv[1:5]); png = sys.argv[5]
S0 = pd.read_parquet("pf/sources.parquet", columns=["ra", "dec", "f_f129"])
S0["m"] = -2.5 * np.log10(S0.f_f129.where(S0.f_f129 > 0) * 1e-9 / 3631)
S0 = S0[S0.m <= MAG + 2]
tt = np.arange(-300, 301)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(9, 4))
for item in sys.argv[6:]:
    npz, wp = item.split(":")
    with asdf.open(wp) as af: w = af.tree["roman"]["wcs_l2"]
    ra0, de0 = w(2044, 2044)
    S = S0[(np.abs(S0.dec - de0) < 0.3) & (np.abs((S0.ra - ra0) * np.cos(np.radians(de0))) < 0.3)].copy()
    S["x0"], S["y0"] = w.invert(S.ra.values, S.dec.values, with_bounding_box=False)
    S = S[(S.x0 > -200) & (S.x0 < 4300) & (S.y0 > -400) & (S.y0 < 4500)].reset_index(drop=True)
    D = np.load(npz); d = D["data"].astype(float); d[(D["dq"] & 1) != 0] = np.nan
    S["xt"] = S.x0 + a0 + cx * (S.x0 - 2044) + cy * (S.y0 - 2044)
    st = S[(S.m >= 15) & (S.m <= MAG) & (S.xt > 320) & (S.xt < 3768) & (S.y0 > 320) & (S.y0 < 3768)]
    profs = []
    for _, r in st.iterrows():
        nb = S[(np.abs(S.xt - r.xt) < 15) & (np.abs(S.y0 - r.y0) < 300) & (S.m <= r.m + 2)]
        if len(nb) > 1: continue
        yy = np.round(r.y0 - tt).astype(int); xc = int(round(r.xt))
        cp = np.nanmedian(d[int(r.y0) - 60:int(r.y0) + 61, xc - 6:xc + 7], axis=0)
        if not np.isfinite(cp).any(): continue
        xc = xc - 6 + int(np.nanargmax(cp))
        col = np.nansum(d[yy, xc - 2:xc + 3], axis=1)
        bg = np.nanmedian(np.c_[d[yy, xc - 40:xc - 12], d[yy, xc + 13:xc + 41]], axis=1) * 5
        p = col - bg; s = np.nanpercentile(p, 95)
        if s > 0: profs.append(p / s)
    if not profs:
        print(f"{os.path.basename(npz)}: no usable star"); continue
    med = np.nanmedian(profs, axis=0)
    ib = np.argmax(med > 0.5); ir = len(tt) - 1 - np.argmax(med[::-1] > 0.5); i10 = np.argmax(med > 0.1)
    print(f"{os.path.basename(npz)}: {len(profs)} stars; t_blue0 (10% onset + 2) {tt[i10] + 2}; stacked 50% crossings {tt[ib]} / {tt[ir]}")
    ax.plot(tt, med, lw=0.8, label=f"{os.path.basename(npz)[:-10]} ({len(profs)})")
ax.axhline(0.5, color="k", lw=0.5); ax.set_xlabel("t = -(y - y0)"); ax.legend(fontsize=6); plt.tight_layout(); plt.savefig(png, dpi=90)

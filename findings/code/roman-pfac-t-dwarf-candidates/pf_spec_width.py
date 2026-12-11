"""Cross-dispersion width of isolated field-model stars per exposure (pf/PLAN.md S2 addendum, exposure-quality rule).
Stars: rows of a pf_spec_field.py *_field_stars.csv for that exposure with 16 <= F129 <= 18.5, centroid scatter <= 0.6 px,
>= 60% rows used, finite 50% edges. For each star, pixels within +-7 px of its fitted line x = x0 + a + b (y - y0) over
the rows between its 50% edges (5 rows inside each) are background-subtracted per row (median 12-40 px either side),
normalised by the row's 7-px sum, and stacked at their offsets u = x - line (0.25-px bins, median). A pixel-integrated
Gaussian (as in pf_spec_fm.py) plus a constant is fitted -> sigma. Doubling: largest secondary maximum 2-5 px from the main
peak, relative to the main peak (> 0.25 counts as doubled).
Usage: python -I pf_spec_width.py <field_stars.csv> <npz> [<npz> ...]   (exposure stem = npz file name)"""
import sys, os, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy.special import erf
from scipy.optimize import curve_fit

R = pd.read_csv(sys.argv[1])
gpi = lambda u, A, mu, s, c: A * 0.5 * (erf((u - mu + 0.5) / (np.sqrt(2) * s)) - erf((u - mu - 0.5) / (np.sqrt(2) * s))) + c
out = []
for npz in sys.argv[2:]:
    exp = os.path.basename(npz)[:-4]
    G = R[(R.exp == exp) & (R.m_f129 >= 16) & (R.m_f129 <= 18.5) & (R.scatter <= 0.6) & (R.frac_rows >= 0.6) & np.isfinite(R.t_blue) & np.isfinite(R.t_red)]
    D = np.load(npz); d = D["data"].astype(float); d[(D["dq"] & 1) != 0] = np.nan
    for _, r in G.iterrows():
        tt = np.arange(np.ceil(r.t_blue + 5), np.floor(r.t_red - 5))
        yy = np.round(r.y0 - tt).astype(int)
        yy = yy[(yy >= 0) & (yy < 4088)]
        xc = r.x0 + r.a + r.b * (yy - r.y0)
        X = (np.round(xc).astype(int) - 40)[:, None] + np.arange(81)[None, :]
        if X.min() < 0 or X.max() > 4087: continue
        V = d[yy[:, None], X]; U = X - xc[:, None]
        bg = np.nanmedian(np.where((np.abs(U) >= 12) & (np.abs(U) <= 40), V, np.nan), 1)
        V = V - bg[:, None]
        s7 = np.nansum(np.where(np.abs(U) <= 3.5, V, 0), 1)
        ok = s7 > 0
        Vn = V[ok] / s7[ok][:, None]; Un = U[ok]
        m = np.abs(Un) <= 7
        u, v = Un[m], Vn[m]
        bins = np.arange(-7, 7.01, 0.25); c = 0.5 * (bins[1:] + bins[:-1])
        idx = np.digitize(u, bins) - 1
        prof = np.array([np.nanmedian(v[idx == k]) if (idx == k).sum() >= 5 else np.nan for k in range(len(c))])
        ok2 = np.isfinite(prof)
        try:
            p, _ = curve_fit(gpi, c[ok2], prof[ok2], p0=[1, 0, 1, 0], maxfev=5000)
        except Exception:
            continue
        sig = abs(p[2])
        j0 = np.nanargmax(prof); pk = prof[j0]
        sec = [prof[k] for k in range(len(c)) if 2 <= abs(c[k] - c[j0]) <= 5 and np.isfinite(prof[k])
               and k > 0 and k < len(c) - 1 and prof[k] >= np.nanmax(prof[max(k - 2, 0):k + 3])]
        dbl = (max(sec) - p[3]) / (pk - p[3]) if sec else 0.0
        out.append(dict(exp=exp, ra=r.ra, dec=r.dec, m=r.m_f129, x0=r.x0, y0=r.y0, sigma=sig, mu=p[1], doubling=dbl, nrows=int(ok.sum())))
    del d
O = pd.DataFrame(out)
print(O.groupby("exp").agg(n=("sigma", "size"), sigma_med=("sigma", "median"), sigma_mad=("sigma", lambda s: 1.4826 * np.median(np.abs(s - s.median()))),
                           frac_doubled=("doubling", lambda s: float((s > 0.25).mean())), dbl_med=("doubling", "median")).round(3).to_string())
O.to_csv(sys.argv[1].replace("_field_stars.csv", "_widths.csv"), index=False)

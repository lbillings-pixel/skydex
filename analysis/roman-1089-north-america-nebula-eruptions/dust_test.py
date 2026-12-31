"""Could thinning dust alone explain the brightening of one star? Rise in J, H, K since UKIDSS against published dust laws (rise in J and H for the measured rise in K).
usage: dust_test.py <ukidss.parquet> <spherex dir> <name> <ra> <dec>"""
import sys, numpy as np, pandas as pd
u = pd.read_parquet(sys.argv[1], columns=["ra", "dec", "j", "ej", "h", "eh", "k1", "k2", "y1", "y2"]); n, ra, de = sys.argv[3], float(sys.argv[4]), float(sys.argv[5]); d = np.hypot((u.ra - ra) * np.cos(np.radians(de)), u.dec - de) * 3600; r = u.loc[d.idxmin()]; assert d.min() < .5; now, old = {}, dict(J=r.j, H=r.h, K=r.k1)
for b in "JHK":
    t = pd.read_csv(f"{sys.argv[2]}/{n if b == 'K' else n + '_' + b}/spherex_k.csv"); s = t[(t.kind == "star") & t.K.notna()]; c = t[(t.kind == "control") & t.K.notna()]; now[b] = s.K.median(); print(f"{b}: UKIDSS {old[b]:.2f} ({r.y1:.1f}), SPHEREx {s.K.median():.2f}, scatter {s.K.std():.2f}, {len(s)} exposures {s.year.min():.2f} to {s.year.max():.2f}, range {s.K.quantile(.1):.2f} to {s.K.quantile(.9):.2f} | rise {old[b] - now[b]:.2f} mag | controls (change):", {round(float(k), 2): round(float(g.K.median() - k), 2) for k, g in c.groupby('k2mass')} or "none")
rise = {b: old[b] - now[b] for b in "JHK"}; print(f"K in {r.y2:.1f}: {r.k2:.2f}; rise since then {r.k2 - now['K']:.2f}")
for law, aj, ah in (("Indebetouw+ 2005", 2.50, 1.55), ("Nishiyama+ 2006", 3.02, 1.73)):
    print(f"{law}: dust alone, for a rise of {rise['K']:.2f} in K, gives {aj * rise['K']:.2f} in J and {ah * rise['K']:.2f} in H; measured {rise['J']:.2f} and {rise['H']:.2f}")
print(f"colour H-K: {old['H'] - old['K']:.2f} then, {now['H'] - now['K']:.2f} now")

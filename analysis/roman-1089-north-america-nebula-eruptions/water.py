"""Water vapour and ice in SPHEREx spectra, by the rule of amendment A14 (written before any spectrum was looked at). The continuum is a straight line in ln(flux) against wavelength^-1.6, in which pure reddening is a straight line.
usage: water.py [n=<resamples, 500 by the plan>] <spectrum.csv> [...]"""
import sys, numpy as np, pandas as pd
BAND = {"water 1.4": ((1.24, 1.32), (1.36, 1.46), (1.56, 1.66)), "water 1.9": ((1.62, 1.72), (1.80, 1.98), (2.08, 2.22)), "water ice 3.05": ((2.25, 2.42), (2.95, 3.15), (3.60, 3.80)), "CO2 ice 4.25": ((4.05, 4.18), (4.22, 4.30), (4.36, 4.42))}
rng = np.random.default_rng(14); x = lambda w: w ** -1.6
NB = int(sys.argv.pop(1)[2:]) if sys.argv[1].startswith("n=") else 500
for f in sys.argv[1:]:
    A = pd.read_csv(f); A = A[A.flux_mjy.notna() & (A.flux_mjy > 0) & (A.flux_mjy > 3 * A.err)]
    for kind, t in A.groupby("kind"):
        print(f"{f.replace(chr(92), '/').split('/')[-2]} {kind} K(2000) {t.k2mass.iloc[0]:.2f}: {len(t)} values")
        for n, (a, b, c) in BAND.items():
            q = [t[t.wl.between(*z)] for z in (a, b, c)]
            if min(map(len, q)) < 3: print(f"   {n}: too few values {[len(z) for z in q]}"); continue
            def depth(u):
                s = pd.concat([u[0], u[2]]); p = np.polyfit(x(s.wl), np.log(s.flux_mjy), 1); return 1 - np.exp(np.median(np.log(u[1].flux_mjy) - np.polyval(p, x(u[1].wl))))
            d = depth(q); e = np.std([depth([z.iloc[rng.integers(0, len(z), len(z))] for z in q]) for _ in range(NB)]); print(f"   {n}: depth {d:+.3f} +- {e:.3f} ({d / e:.1f} sigma), values {[len(z) for z in q]} | 10 per cent and 5 sigma: {d >= .1 and d >= 5 * e}")

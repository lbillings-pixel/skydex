"""Recall test for the high-motion branch (eu/PLAN.md): synthetic movers built from real stationary point sources.
Pick Roman point-like objects with a Euclid point-like counterpart (|pm| small in pm_objects.parquet); for each, draw
a velocity (|v| log-uniform 0.05-2"/yr, random direction), REPLACE its Euclid detections by copies shifted by
-v * (tR - tk) (so the track ends at the Roman position), and run the same search as eu_hpm.py on those objects only.
Writes <caldir>/inj_det.parquet (modified Euclid detections) and the injected list; then call eu_hpm.py on a caldir copy.
Usage: python -I eu_inject.py <caldir> <injdir> [n=1500] [seed=7] [vmin=0.05] [vmax=2.0] [pool=vis|dropout]  (arcsec/yr)
pool=dropout: VIS-undetected compact sources (visfrac < 0.2, Roman rext < 0.5, |pm| < 50 mas/yr, >= 8 Euclid epochs)."""
import sys, os, shutil, numpy as np, pandas as pd

cd, idir = sys.argv[1], sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 7)
YR = 365.25
os.makedirs(idir, exist_ok=True)
F = pd.read_parquet(os.path.join(cd, "pm_objects.parquet"))
RO = pd.read_parquet(os.path.join(cd, "rom_objects.parquet"))
E = pd.read_parquet(os.path.join(cd, "euc_det.parquet"))
# stationary-ish point sources seen by both: Euclid point-like, Roman compact, fitted |pm| < 15 mas/yr, >= 8 Euclid epochs
if (sys.argv[7] if len(sys.argv) > 7 else "vis") == "dropout":
    pool = F[(F.visfrac < 0.2) & (F.rext < 0.5) & (F.pm < 50) & (F["ne"] >= 8) & (F.rnights >= 2) & np.isfinite(F.mj)]
else:
    pool = F[(F.plp > 0.5) & (F.rext < 0.5) & (F.pm < 15) & (F["ne"] >= 8) & (F.rnights >= 2)]
pick = pool.sample(min(n, len(pool)), random_state=int(rng.integers(1e9)))
vmin = float(sys.argv[5]) if len(sys.argv) > 5 else 0.05; vmax = float(sys.argv[6]) if len(sys.argv) > 6 else 2.0
v = np.exp(rng.uniform(np.log(vmin), np.log(vmax), len(pick))); th = rng.uniform(0, 2 * np.pi, len(pick))
pick = pick.assign(vx_in=v * np.cos(th), vy_in=v * np.sin(th), v_in=v)
E = E.copy()
idx = E.cid.isin(pick.cid)
mp = pick.set_index("cid")
dt = (E.loc[idx, "cid"].map(mp.rt) - E.loc[idx, "t"]) / YR
# re-anchor: the object's Euclid positions are first moved to the Roman position (removing its tiny real motion), then back-propagated
E.loc[idx, "xa"] = E.loc[idx, "cid"].map(mp.rx) - E.loc[idx, "cid"].map(mp.vx_in) * dt
E.loc[idx, "ya"] = E.loc[idx, "cid"].map(mp.ry) - E.loc[idx, "cid"].map(mp.vy_in) * dt
# add the real per-epoch scatter back: each detection's residual from its own cluster median
for c in ("xa", "ya"):
    orig = pd.read_parquet(os.path.join(cd, "euc_det.parquet"), columns=["cid", c])[c]
    E.loc[idx, c] += (orig[idx] - orig[idx].groupby(E.loc[idx, "cid"]).transform("median")).values
E.to_parquet(os.path.join(idir, "euc_det.parquet"), index=False)
RO[RO.index.isin(pick.rid)].to_parquet(os.path.join(idir, "rom_objects.parquet"))
pick.to_parquet(os.path.join(idir, "injected.parquet"), index=False)
print(f"injected {len(pick)} movers from a pool of {len(pool)}; VIS mag range {pick.mvis.min():.1f}-{pick.mvis.max():.1f}")

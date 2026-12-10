"""Recall of the standard branch with the final rule (eu_std2.py), from injections re-clustered and re-fitted end to end
(eu_inject.py 0.01-0.4"/yr -> eu_pm.py -> eu_plx.py on <injdir>). Calibration (k, galaxy floor) comes from the real run.
A recovery = the injected Roman object (same rid) is paired, passes the rule, and its fitted PM is within
max(3 sigma_eff, 10%) of the injected value per axis. Usage: python -I eu_recall_std.py <caldir> <injdir>"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule
cd, idir = sys.argv[1], sys.argv[2]
k, fl, _ = calib(cd, load(cd))
F = load(idir); F["sel"], F["seff"], _ = rule(F, k, fl)
I = pd.read_parquet(os.path.join(idir, "injected.parquet"))[["rid", "vx_in", "vy_in", "v_in", "mvis"]]
X = I.merge(F[["rid", "pm5x", "pm5y", "sel", "seff", "rchi5"]], on="rid", how="left")
X["paired"] = X.pm5x.notna()
tolx = np.maximum(3 * X.seff, 0.1 * X.v_in * 1000)
X["ok"] = X.sel.fillna(False).astype(bool) & (np.abs(X.pm5x - X.vx_in * 1000) < tolx) & (np.abs(X.pm5y - X.vy_in * 1000) < tolx)
X["vbin"] = pd.cut(X.v_in * 1000, [10, 20, 30, 50, 80, 120, 200, 300, 400])
X["mbin"] = pd.cut(X.mvis, [17, 20, 21, 22, 23, 24, 26])
print(f"injected {len(X)}; paired {X.paired.sum()}; recovered {X.ok.sum()}")
print("by |v| (mas/yr): paired fraction, recall"); print(X.groupby("vbin", observed=True).agg(paired=("paired", "mean"), recall=("ok", "mean"), n=("ok", "size")).round(3).to_string())
print("by VIS mag, |v| 50-200 mas/yr:"); s = X[(X.v_in >= 0.05) & (X.v_in < 0.2)]
print(s.groupby("mbin", observed=True).agg(paired=("paired", "mean"), recall=("ok", "mean"), n=("ok", "size")).round(3).to_string())

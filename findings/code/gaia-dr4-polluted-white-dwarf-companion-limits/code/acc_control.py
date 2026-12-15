"""Positive control for the curvature model: compare our acceleration/jerk fit with DR4 nss_acceleration_astro
(JerkColour) for the S40 stars that have one. Uses the official EPOCH_FLAGS_NSS mask, per-transit binning and the
DR4 astrometric jitter. Usage: python acc_control.py <source_id> [...]"""
import os
import sys

import numpy as np
import pandas as pd

import dr4epoch as de
import search
import tap

for sid in map(int, sys.argv[1:]):
    cat = f"raw/acc_{sid}.csv"
    if not os.path.exists(cat):
        tap.sync(f"SELECT * FROM gaiadr4.nss_acceleration_astro WHERE source_id={sid}", cat)
    r = pd.read_csv(cat).iloc[0]
    fl = f"raw/flnss_{sid}.csv"
    if not os.path.exists(fl):
        de.fetch_nss_flags(sid, fl)
    ft = pd.read_csv(fl)
    stype = r.solution_type if r.solution_type in set(ft.solution_type) else ft.solution_type.iloc[0]
    dc, _ = de.read_ccd(f"data/ep/ep_{sid}.csv", mask=de.nss_mask(fl, stype), drop_sm=False)
    g = []
    for tid, x in dc.groupby("transit_id"):
        wt = 1 / x.err.values ** 2
        g.append(dict(t_ns=np.sum(wt * x.t_ns) / wt.sum(), theta=np.sum(wt * x.theta) / wt.sum(),
                      w=np.sum(wt * x.w) / wt.sum(), err=1 / np.sqrt(wt.sum()), fw=x.fw.iloc[0]))
    g = pd.DataFrame(g)
    g["dt"] = (g.t_ns - de.T_REF_NS) / de.NS_PER_YR
    jit = r.get("astrometric_jitter", 0.0)
    jit = 0.0 if pd.isna(jit) else jit
    sig = np.sqrt(g.err.values ** 2 + jit ** 2)
    p, C, _, chi2 = de.wls(search.design_curv(g), g.w.values, sig)
    e = np.sqrt(np.diag(C))
    print(f"{sid} {r.solution_type} (mask {stype}) n={len(g)} jitter={jit:.4f}")
    for k, (col, i) in enumerate((("acceleration_ra", 5), ("acceleration_dec", 6),
                                  ("derivative_acceleration_ra", 7), ("derivative_acceleration_dec", 8))):
        v, ve = r.get(col, np.nan), r.get(col + "_error", np.nan)
        print(f"   {col:28s} ours {p[i]:+.4f} +- {e[i]:.4f}   DR4 {v:+.4f} +- {ve:.4f}   "
              f"diff {(p[i] - v) / np.hypot(e[i], ve):+.2f} sigma")

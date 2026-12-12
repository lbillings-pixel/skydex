"""Effective search area per stratum (pre-registration A2/A3): grid points (2" spacing) in each ring that are outside
the Vega spike-ray mask (2") and mask M2 (10" from Gaia G < 14), with F146 coverage >= 3 and F087, F062 coverage >= 8
(the minimum for S1, S5 and S6). Also the contaminant expectation per stratum from the control-annulus survivor
density, with the Poisson probability table P(N >= n) for n = 0..30.

Usage: uv run --no-sync python tools/areas.py data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseB outputs/phaseD
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import poisson

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from dev_checks import coverage_count, perp  # noqa: E402
from footprints import EPOCH, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

STRATA = [(3, 5), (5, 10), (10, 15)]
STEP = 2.0


def main():
    gdir, gaia, phaseb, out = sys.argv[1:5]
    vra, vdec = vega_at(EPOCH)
    g = np.arange(-900, 900 + STEP, STEP)
    X, Y = np.meshgrid(g, g)
    P = np.c_[X.ravel(), Y.ravel()]
    r = np.hypot(P[:, 0], P[:, 1]) / 60
    P, r = P[(r >= 3) & (r < 15)], r[(r >= 3) & (r < 15)]
    pas = pd.read_csv(os.path.join(phaseb, "spike_pa.csv")).pa_center.values
    ga = pd.read_csv(gaia)
    ga = ga[ga.phot_g_mean_mag < 14]
    dt = EPOCH - ga.ref_epoch
    gx, gy = tp((ga.ra + ga.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(ga.dec))).values,
                (ga.dec + ga.pmdec.fillna(0) * dt / 3.6e6).values, vra, vdec)
    ok_spike = perp(P[:, 0], P[:, 1], pas) > 2.0
    ok_m2 = np.array([len(h) == 0 for h in cKDTree(np.c_[gx, gy]).query_ball_point(P, 10.0)])
    cov = {f: coverage_count(pd.read_csv(os.path.join(gdir, f"foot_{f}.csv")), P, vra, vdec)
           for f in ("f146", "f087", "f062")}
    ok_cov = (cov["f146"] >= 3) & (cov["f087"] >= 8) & (cov["f062"] >= 8)
    px = STEP * STEP / 3600.0
    rows = []
    for a, b in STRATA:
        k = (r >= a) & (r < b)
        rows.append(dict(stratum=f"{a}-{b}", annulus_arcmin2=round(np.pi * (b * b - a * a), 1),
                         grid_arcmin2=round(k.sum() * px, 1),
                         after_spike=round((k & ok_spike).sum() * px, 1),
                         after_m2=round((k & ok_spike & ok_m2).sum() * px, 1),
                         effective_arcmin2=round((k & ok_spike & ok_m2 & ok_cov).sum() * px, 1),
                         median_ncov_f146=int(np.median(cov["f146"][k & ok_cov])) if (k & ok_cov).any() else 0))
    A = pd.DataFrame(rows)
    S = pd.read_csv(os.path.join(out, "survivors_control.csv"))
    actl = A.loc[A.stratum == "10-15", "effective_arcmin2"].item()
    for lst in ("primary", "secondary"):
        dens = (S.list == lst).sum() / actl
        A[f"expected_{lst}"] = (A.effective_arcmin2 * dens).round(2)
    A.to_csv(os.path.join(out, "areas.csv"), index=False)
    L = [A.to_string(index=False)]
    for lst in ("primary", "secondary"):
        L.append(f"\nPoisson P(N >= n) for the {lst} list:")
        for _, row in A[A.stratum != "10-15"].iterrows():
            mu = row[f"expected_{lst}"]
            ns = range(0, 31) if lst == "primary" else range(int(mu * 0.5), int(mu * 1.6) + 1, max(1, int(mu / 20)))
            L.append(f"  {row.stratum} (mu={mu}): " + ", ".join(f"{n}:{poisson.sf(n - 1, mu):.3g}" for n in ns))
    txt = "\n".join(L)
    open(os.path.join(out, "areas.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()

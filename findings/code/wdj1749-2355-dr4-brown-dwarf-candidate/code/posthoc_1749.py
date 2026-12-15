"""POST HOC (after R1-R8 results): WDJ174935.61-235500.63.
(a) the near-tied 17.27 d peak: polished orbit and implied dark mass, and the beat period with 13.07 d;
(b) neighbour geometry: can the G = 20.7 source at 1.56 arcsec fall inside the target's AF window on any transit?
    Nominal AF window for G > 13: 12 AL x 12 AC pixels (AL pixel 58.9 mas, AC 176.8 mas): |dAL| < 0.354",
    |dAC| < 1.061". Uses the actual transit scan angles.
(c) orbit signal vs the neighbour's along-scan offset (does the orbit dchi2 come from transits where the
    neighbour is AL-close?)."""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import dr4epoch as de  # noqa: E402
import search  # noqa: E402

SID = 4068499305485306240
S = pd.read_csv("data/s40.csv", dtype={"source_id": "int64"}).set_index("source_id").loc[SID]
nm = pd.read_csv("data/noise_model.csv")
k = int(np.clip(np.searchsorted(nm.g_hi.values, S.phot_g_mean_mag, side="right"), 0, len(nm) - 1))
d, sig, _ = search.prepare(f"data/ep/ep_{SID}.csv", float(nm.s_G.values[k]))
c5 = de.wls(de.design5(d), d.w.values, sig)[3]
mwd, plx = 0.568, float(S.parallax)
out = {}


def best_orbit(P0):
    best = (np.inf, None)
    for P in P0 * np.exp(np.linspace(-0.002, 0.002, 41)):
        for e in (0.0, 0.15, 0.3, 0.45, 0.6, 0.75):
            for ph in range(16 if e > 0 else 1):
                tp = ph / 16 * P / 365.25
                p, C, _, c = de.wls(de.design_orbit(d, P, e, tp), d.w.values, sig)
                if c < best[0]:
                    best = (c, (P, e, tp, p, C))
    c, (P, e, tp, p, C) = best
    a0 = de.thiele_innes_to_campbell(*p[5:9])[0]
    Py = P / 365.25
    m = brentq(lambda m: (Py ** 2 * (mwd + m)) ** (1 / 3) * m / (mwd + m) - a0 / plx, 1e-7, 10) * 1047.57
    return dict(P=P, e=e, dchi2=c5 - c, a0=a0, m_MJ=m)


out["orbit_13d"] = best_orbit(13.0695)
out["orbit_17d"] = best_orbit(17.267)
out["beat_period_d"] = 1 / abs(1 / 13.0695 - 1 / 17.267)

nb = pd.read_csv("short_period/out/r8_cones.csv")
nb = nb[(nb.target == SID) & (nb.source_id != SID)].sort_values("sep_arcsec").iloc[0]
ra0, dec0 = 267.398880, -23.917465
dx = (nb.ra - ra0) * np.cos(np.radians(dec0)) * 3600  # arcsec east
dy = (nb.dec - dec0) * 3600
psi = d.theta.values  # scan position angle as used in the design matrix: w = sin(psi) dRA* + cos(psi) dDec
dAL = np.sin(psi) * dx + np.cos(psi) * dy
dAC = np.cos(psi) * dx - np.sin(psi) * dy
inwin = (np.abs(dAL) < 0.354) & (np.abs(dAC) < 1.061)
out.update(neighbour_sep=float(nb.sep_arcsec), neighbour_G=float(nb.phot_g_mean_mag),
           n_transits=int(len(d)), n_in_window=int(inwin.sum()),
           min_abs_dAL=float(np.abs(dAL).min()), dAC_at_min_dAL=float(np.abs(dAC)[np.argmin(np.abs(dAL))]))
# (c) orbit dchi2 from transits with the neighbour AL-closest (lowest third of |dAL|) left out
P, e = out["orbit_13d"]["P"], out["orbit_13d"]["e"]
keep = np.abs(dAL) > np.quantile(np.abs(dAL), 1 / 3)
dd = d[keep].reset_index(drop=True)
tps = [ph / 16 * P / 365.25 for ph in range(16)]
c5k = de.wls(de.design5(dd), dd.w.values, sig[keep])[3]
out["dchi2_13d_without_ALclose_third"] = float(c5k - min(de.wls(de.design_orbit(dd, P, e, t), dd.w.values, sig[keep])[3]
                                                         for t in tps))
out["expected_if_uniform"] = out["orbit_13d"]["dchi2"] * 2 / 3
print(json.dumps(out, indent=1, default=float))
json.dump(out, open("short_period/out/posthoc_1749.json", "w"), indent=1, default=float)

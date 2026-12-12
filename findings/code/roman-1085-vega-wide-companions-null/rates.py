"""Inputs for the excess test (amendment 2), without colours of primary-zone sources.

(1) Parent counts (parent stage of run_selection.py: S1, S2, masks, S4; no colours) per tier and stratum.
(2) Control annulus: colour-stage survival fraction (survivors / parent) by tier, by radius half (10-12.5, 12.5-15')
    and by F087 coverage (8-15, 16-23, >= 24), with binomial 68% intervals, to test whether area or parent scaling
    is adequate.

Usage: uv run --no-sync python tools/rates.py data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseB outputs/phaseD
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import beta

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from dev_checks import coverage_count  # noqa: E402
from footprints import EPOCH, vega_at  # noqa: E402
from run_selection import parent_stage  # noqa: E402


def ci(k, n):
    lo = beta.ppf(0.16, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.84, k + 1, n - k) if k < n else 1.0
    return lo, hi


def main():
    gdir, gaia, phaseb, out = sys.argv[1:5]
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    pas = pd.read_csv(os.path.join(phaseb, "spike_pa.csv")).pa_center.values
    L = []
    rows = []
    for a, b in ((3, 5), (5, 10), (10, 15)):
        X = parent_stage(G, [(a, b)], pas, gaia)
        c = X.list.value_counts()
        rows.append(dict(stratum=f"{a}-{b}", **{t: int(c.get(t, 0)) for t in ("bright", "faint", "secondary")}))
    P = pd.DataFrame(rows)
    P.to_csv(os.path.join(out, "parent_counts.csv"), index=False)
    L.append("(1) parent counts (no colours) per stratum and tier:\n" + P.to_string(index=False))

    X = parent_stage(G, [(10, 15)], pas, gaia)
    S = pd.read_csv(os.path.join(out, "survivors_control.csv"))
    X["surv"] = X.g.isin(set(S.g))
    vra, vdec = vega_at(EPOCH)
    X["ncov_f087"] = coverage_count(pd.read_csv(os.path.join(gdir, "foot_f087.csv")), X[["x", "y"]].values, vra, vdec)
    X["half"] = np.where(X.r_arcmin < 12.5, "10-12.5", "12.5-15")
    X["covbin"] = pd.cut(X.ncov_f087, [-1, 7, 15, 23, 99], labels=["<8", "8-15", "16-23", ">=24"])
    out_rows = []
    for by in ("half", "covbin"):
        for (t, v), d in X.groupby(["list", by], observed=True):
            k, n = int(d.surv.sum()), len(d)
            lo, hi = ci(k, n)
            out_rows.append(dict(by=by, tier=t, value=str(v), parent=n, survivors=k, frac=round(k / n, 4),
                                 lo68=round(lo, 4), hi68=round(hi, 4)))
    R = pd.DataFrame(out_rows)
    R.to_csv(os.path.join(out, "control_survival.csv"), index=False)
    L.append("(2) control-annulus survival fraction (colour stage) by radius half and F087 coverage:\n"
             + R.to_string(index=False))
    txt = "\n".join(L)
    open(os.path.join(out, "rates.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()

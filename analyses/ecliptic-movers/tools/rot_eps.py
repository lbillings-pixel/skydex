"""Rotation pipeline, stage R5: completeness (section 5.2) and error rates from the variable-trail injections
of docs/04_prereg_rotation.md, tabulated from rot_period.py's injections_recovery.csv. Fits nothing.

Every injection counts; one with < 20 usable epochs is a failure (section 11, R2). "Recovered" is rot_period.py's:
U >= 2 at the true rotation period (half or double is a failure).

Schemes (section 11, remedy B):
  B       labels from rot_period.py --empirical-fap (the headline);
  frozen  labels from rot_period.py without it (the method as frozen, FAP <= 1e-3 parametric);
  A       the frozen rows with U >= 1 kept only if the global parametric FAP <= 7.9e-7 (other cuts unchanged).

Split by brightness as for the leave-one-host-out null check: each injection's S/N is section 2's quantity (rot_select.py:
median F2/e2 of usable rows in its best segment); the edges are the terciles of best_snr_med over the selected objects.
An injection that would fail the section 2 rule (no segment with >= 20 usable epochs over >= 1.7 h at S/N >= 10, or no
usable row) goes to its own bin "fails s2"; the three terciles hold the injections that pass. The host's own tercile is a
column too. Also split by injected AB magnitude, P, amplitude.
An injection with no row in injections_recovery.csv (no photometry at all) is a failure, labelled "no photometry".
Error rates are given over all injections and over convention-respecting shapes (|harmonic 2| largest).

eps_i lookup for section 7 (fixed before R5 ran): for an object in S/N tercile s with fitted P and amplitude, eps_i is the
recovered fraction of the injections that pass section 2 in cell (s, P bin, amplitude bin) of eps_cells_<scheme>.csv.
If that cell has n < 15, the amplitude bins >= 0.1 mag of (s, P bin) are pooled; if still n < 15, the P bins on the
same side of 2.2 h are pooled too. Terciles are never pooled (eps depends most on S/N). The level used and its n are in
the table.

Usage: python -I rot_eps.py <r5 dir with inj_*.parquet> <B period dir> <frozen period dir> <params.csv> <selection.csv> <out dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

T_A = 7.9e-7
UGE1 = ("U=1", "U=2", "U=3")
FAST_PBINS = ("(0.399, 1.0]", "(1.0, 2.2]")


def cp(k, n, cl=0.68):
    if n == 0:
        return np.nan, np.nan
    a = (1 - cl) / 2
    return (float(beta.ppf(a, k, n - k + 1)) if k > 0 else 0.0, float(beta.ppf(1 - a, k + 1, n - k)) if k < n else 1.0)


def inj_snr(rdir):
    out = {}
    for f in sorted(rdir.glob("inj_*.parquet")):
        A = pd.read_parquet(f, columns=["inj_id", "seg", "t_h", "usable", "F2", "e2"])
        A = A[A.usable.fillna(False).astype(bool)]
        for iid, g in A.groupby("inj_id"):
            best = None
            for s, h in g.groupby("seg"):
                n, span = len(h), float(h.t_h.max() - h.t_h.min())
                snr = float(np.nanmedian((h.F2 / h.e2).to_numpy(float)))
                ok = n >= 20 and span >= 1.7 and snr >= 10
                if best is None or (ok, snr) > best:
                    best = (ok, snr)
            out[int(iid)] = best
    return out


def eps_cells(D):
    """Section 7 lookup (see the module docstring): cells over injections that pass section 2."""
    P = D[D.snr_bin != "fails s2"]
    rows = []
    for s in ("faint", "mid", "bright"):
        for pb in sorted(D.Pbin.unique()):
            for ab in sorted(D.Abin.unique()):
                g = P[(P.snr_bin == s) & (P.Pbin == pb) & (P.Abin == ab)]
                level = "cell"
                if len(g) < 15:
                    g = P[(P.snr_bin == s) & (P.Pbin == pb) & (P.amp_mag >= 0.1)]
                    level = "pooled amplitude >= 0.1"
                if len(g) < 15:
                    fast = pb in FAST_PBINS
                    g = P[(P.snr_bin == s) & (P.Pbin.isin(FAST_PBINS) == fast) & (P.amp_mag >= 0.1)]
                    level = "pooled amplitude >= 0.1 and P bins " + ("< 2.2 h" if fast else ">= 2.2 h")
                k, n = int(g.recovered.sum()), len(g)
                lo, hi = cp(k, n)
                rows.append({"snr_bin": s, "Pbin": pb, "Abin": ab, "level": level, "n": n, "k": k,
                             "eps": k / n if n else np.nan, "lo68": lo, "hi68": hi})
    return pd.DataFrame(rows)


def rates(D, rec):
    k, n = int(D[rec].sum()), len(D)
    lo, hi = cp(k, n)
    return {"n": n, "k": k, "eps": k / n if n else np.nan, "lo68": lo, "hi68": hi}


def main():
    rdir, bdir, fdir, prm, sel, out = map(Path, sys.argv[1:7])
    out.mkdir(parents=True, exist_ok=True)
    Q = pd.read_csv(prm)
    S = pd.read_csv(sel)
    t1, t2 = np.quantile(S[S.selected].best_snr_med.to_numpy(float), [1 / 3, 2 / 3])
    best = inj_snr(rdir)
    Q["snr"] = Q.inj_id.map(lambda i: best[i][1] if i in best else np.nan)
    Q["passes_s2"] = Q.inj_id.map(lambda i: bool(best[i][0]) if i in best else False)

    def tercile(x):
        return np.where(x <= t1, "faint", np.where(x <= t2, "mid", "bright"))

    Q["snr_bin"] = np.where(Q.passes_s2, tercile(Q.snr.fillna(0).to_numpy()), "fails s2")
    hs = S.set_index("oid").best_snr_med
    Q["host_snr_bin"] = tercile(Q.host.map(hs).to_numpy(float))
    h = {j: np.hypot(Q[f"a{j}"], Q[f"b{j}"]) for j in (1, 2, 3, 4)}
    Q["convention"] = (h[2] > h[1]) & (h[2] > h[3]) & (h[2] > h[4])
    Q["Pbin"] = pd.cut(Q.P_h, [0.4, 1, 2.2, 4.4, 10], include_lowest=True).astype(str)
    Q["Abin"] = pd.cut(Q.amp_mag, [0.05, 0.1, 0.2, 0.5, 1.0], include_lowest=True).astype(str)
    Q["Mbin"] = pd.cut(Q.mag_ab, [19, 20, 21, 22, 23, 24, 25, 26], include_lowest=True).astype(str)
    Q["Mbin3"] = pd.cut(Q.mag_ab, [19, 22, 24, 26], include_lowest=True).astype(str)
    lines = [f"S/N tercile edges from {int(S.selected.sum())} selected objects: {t1:.2f}, {t2:.2f}",
             f"injections {len(Q)}; per S/N bin " + str(Q.snr_bin.value_counts().to_dict())]
    runs = {"B": pd.read_csv(bdir / "injections_recovery.csv"), "frozen": pd.read_csv(fdir / "injections_recovery.csv")}
    runs["A"] = runs["frozen"].copy()
    dem = runs["A"].label.isin(UGE1) & ~(runs["A"].FAP <= T_A)
    runs["A"].loc[dem, "label"] = "demoted by A"
    runs["A"].loc[dem, ["recovered", "recovered_U3"]] = False
    runs["A"].loc[dem, "fast_claim"] = False
    tabs = []
    for name, R in runs.items():
        assert R.inj_id.is_unique and set(R.inj_id) <= set(Q.inj_id), name
        miss = sorted(set(Q.inj_id) - set(R.inj_id))
        lines.append(f"scheme {name}: {len(miss)} injections with no photometry (counted as failures)")
        D = Q.merge(R[["inj_id", "label", "match", "recovered", "recovered_U3", "fast_claim"]], on="inj_id", how="left")
        D["label"] = D.label.fillna("no photometry")
        D["match"] = D.match.fillna("none")
        D["recovered"] = D.recovered.fillna(False).astype(bool)
        D["fast_claim"] = D.fast_claim.fillna(False).astype(bool)
        lines.append(f"\n=== scheme {name}: labels " + str(D.label.value_counts().to_dict()))
        D["recovered_U3"] = D.recovered_U3.fillna(False).astype(bool)
        eps_cells(D).to_csv(out / f"eps_cells_{name}.csv", index=False)
        for by in (None, "snr_bin", "host_snr_bin", "Mbin", "Pbin", "Abin"):
            for key, g in ([("all", D)] if by is None else D.groupby(by)):
                r = rates(g, "recovered")
                tabs.append({"scheme": name, "by": by or "all", "bin": key, **r})
                lines.append(f"  eps {by or 'all':8s} {str(key):14s} {r['k']:4d}/{r['n']:4d} = {r['eps']:.3f} "
                             f"(68% {r['lo68']:.3f}-{r['hi68']:.3f})")
        for sub, g0 in (("all shapes", D), ("convention", D[D.convention])):
            for lab in ("U=3", "U=2"):
                g = g0[g0.label == lab]
                k = int((g.match != "exact").sum())
                lo, hi = cp(k, len(g))
                lines.append(f"  wrong period {lab} ({sub}): {k}/{len(g)} (68% {lo:.3f}-{hi:.3f})")
            for b in ("all", "fails s2", "faint", "mid", "bright"):
                g = g0 if b == "all" else g0[g0.snr_bin == b]
                slow = g[g.P_h >= 2.2]
                k = int(slow.fast_claim.sum())
                lo, hi = cp(k, len(slow))
                lines.append(f"  slow (P >= 2.2 h) labelled fast, {sub}, {b}: {k}/{len(slow)} (68% {lo:.3f}-{hi:.3f})")
        grid = (D.groupby(["snr_bin", "Mbin3", "Pbin", "Abin"]).recovered.agg(["sum", "count"])
                .reset_index().rename(columns={"sum": "k", "count": "n"}))
        grid.insert(0, "scheme", name)
        grid.to_csv(out / f"eps_grid_{name}.csv", index=False)
        D.to_csv(out / f"injections_{name}.csv", index=False)
    pd.DataFrame(tabs).to_csv(out / "eps_summary.csv", index=False)
    (out / "eps_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

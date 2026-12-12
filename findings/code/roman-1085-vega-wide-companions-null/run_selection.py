"""Phase D: the pre-registered selection (docs/04_prereg.md §4 with amendments 1 and 2).

--zone control  : 10-15 arcmin only (development set, A1).
--zone primary  : 3-5 and 5-10 arcmin. Refused unless --frozen <commit> names a commit that contains this file
                  unchanged and whose docs/freeze_manifest.sha256 matches every listed input file now on disk.

Parent stage (no colours): S1, S2 (psf_flags waived for F146 < 16.5; is_extended true in fewer than half the members),
zone, Vega spike-ray mask (2"), mask M2 (10" from Gaia G < 14), S4 (F146 <= 24.5). Tiers (amendment 2): bright
F146 <= 22.0, faint 22.0-23.3, secondary 23.3-24.5.
Colour stage: S5 (F087), S6 (F062). A vetoing detection is an F087/F062 group with ndet >= 2 within 0.4"; coverage
counts come from the s_region polygons.

Usage: uv run --no-sync python tools/run_selection.py --zone control data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseB outputs/phaseD
"""
import argparse
import hashlib
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from dev_checks import coverage_count, perp, s1  # noqa: E402
from footprints import EPOCH, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

ZONES = {"control": [(10, 15)], "primary": [(3, 5), (5, 10)]}
BRIGHT_MAX, PRIMARY_MAX, SECONDARY_MAX = 22.0, 23.3, 24.5
CUT062 = 3.0
ROOT = __file__.rsplit("tools", 1)[0]
MANIFEST = "docs/freeze_manifest.sha256"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frozen_ok(commit):
    top = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    rel = lambda p: os.path.relpath(os.path.join(ROOT, p), top).replace(os.sep, "/")  # noqa: E731
    try:
        blob = subprocess.check_output(["git", "show", f"{commit}:{rel('tools/run_selection.py')}"])
        man = subprocess.check_output(["git", "show", f"{commit}:{rel(MANIFEST)}"], text=True)
    except subprocess.CalledProcessError:
        return False, "commit lacks run_selection.py or the freeze manifest"
    if blob.replace(b"\r\n", b"\n") != open(__file__, "rb").read().replace(b"\r\n", b"\n"):
        return False, "run_selection.py differs from the frozen commit"
    bad = []
    for line in man.splitlines():
        if line.strip():
            h, p = line.split(None, 1)
            p = p.strip().lstrip("*")
            fp = os.path.join(ROOT, p)
            if p.endswith(".py"):  # code: compare without line-ending differences
                cur = hashlib.sha256(open(fp, "rb").read().replace(b"\r\n", b"\n")).hexdigest()
            else:
                cur = sha256(fp)
            if cur != h:
                bad.append(p)
    return (not bad), ("inputs changed: " + ", ".join(bad)) if bad else "ok"


def bright_star_xy(gaia_csv):
    vra, vdec = vega_at(EPOCH)
    ga = pd.read_csv(gaia_csv)
    ga = ga[ga.phot_g_mean_mag < 14]
    dt = EPOCH - ga.ref_epoch
    return tp((ga.ra + ga.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(ga.dec))).values,
              (ga.dec + ga.pmdec.fillna(0) * dt / 3.6e6).values, vra, vdec)


def parent_stage(G, rings, pas, gaia_csv, log=None):
    def step(name, df):
        if log is not None:
            log.append(f"{name}: {len(df)}")
        return df

    inzone = np.zeros(len(G), bool)
    for lo, hi in rings:
        inzone |= (G.r_arcmin >= lo) & (G.r_arcmin < hi)
    X = step("groups in zone", G[inzone])
    X = step("S1 (ndet>=3, >=50% of coverage, >=2 Vega placements)", X[s1(X)])
    s2 = (X.frac_ext < 0.5) & ((X.psf_flags_med == 0) | (X.mag < 16.5))
    X = step("S2 (is_extended in < half the members; psf_flags = 0, waived for F146<16.5)", X[s2])
    X = step("mask: Vega spike rays 2\"", X[perp(X.x.values, X.y.values, pas) > 2.0])
    gx, gy = bright_star_xy(gaia_csv)
    near = np.array([len(h) > 0 for h in cKDTree(np.c_[gx, gy]).query_ball_point(X[["x", "y"]].values, 10.0)])
    X = step("mask M2: >10\" from Gaia G<14", X[~near])
    X = step(f"S4: F146 <= {SECONDARY_MAX}", X[X.mag <= SECONDARY_MAX]).copy()
    X["list"] = np.select([X.mag <= BRIGHT_MAX, X.mag <= PRIMARY_MAX], ["bright", "faint"], "secondary")
    if log is not None:
        log.append("  parent by tier: " + repr(X.list.value_counts().to_dict()))
    return X


def colour_stage(X, gdir, rule, log):
    vra, vdec = vega_at(EPOCH)
    X = X.copy()
    X["cut087"] = np.interp(X.mag, rule.F146, rule.cut087)
    for flt, cutcol in (("f087", "cut087"), ("f062", None)):
        g2 = pd.read_parquet(os.path.join(gdir, f"grp_{flt}.parquet"))
        g2 = g2[g2.ndet >= 2].reset_index(drop=True)
        foot = pd.read_csv(os.path.join(gdir, f"foot_{flt}.csv"))
        P = X[["x", "y"]].values
        X[f"ncov_{flt}"] = coverage_count(foot, P, vra, vdec)
        d, i = cKDTree(g2[["x", "y"]].values).query(P, distance_upper_bound=0.4)
        hit = np.isfinite(d)
        X[f"mag_{flt}"] = np.where(hit, g2.mag.values[np.minimum(i, len(g2) - 1)], np.nan)
        X[f"ndet_{flt}"] = np.where(hit, g2.ndet.values[np.minimum(i, len(g2) - 1)], 0)
        colour = X[f"mag_{flt}"] - X.mag
        cut = X[cutcol] if cutcol else CUT062
        ok = (X[f"ncov_{flt}"] >= 8) & ((~hit) | (colour >= cut))
        X = X[ok].copy()
        log.append(f"{'S5' if flt == 'f087' else 'S6'} ({flt}: undetected with >=8 coverage, or colour >= cut): {len(X)}")
    return X


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zone", required=True, choices=list(ZONES))
    ap.add_argument("--frozen", default=None)
    ap.add_argument("gdir")
    ap.add_argument("gaia")
    ap.add_argument("phaseb")
    ap.add_argument("out")
    a = ap.parse_args()
    if a.zone == "primary":
        ok, why = frozen_ok(a.frozen) if a.frozen else (False, "no --frozen commit given")
        if not ok:
            sys.exit(f"primary zone refused (A1/A2 freeze): {why}")
    os.makedirs(a.out, exist_ok=True)
    G = pd.read_parquet(os.path.join(a.gdir, "grp_f146.parquet"))
    pas = pd.read_csv(os.path.join(a.phaseb, "spike_pa.csv")).pa_center.values
    rule = pd.read_csv(os.path.join(a.phaseb, "colour_rule.csv"))
    log = []
    rings = ZONES[a.zone]
    X = parent_stage(G, rings, pas, a.gaia, log)
    X = colour_stage(X, a.gdir, rule, log)
    for lst in ("bright", "faint", "secondary"):
        log.append(f"  survivors, {lst} tier: {(X.list == lst).sum()}")
    for lo, hi in rings:
        k = (X.r_arcmin >= lo) & (X.r_arcmin < hi)
        log.append(f"  survivors at {lo}-{hi}': " + ", ".join(f"{t} {(k & (X.list == t)).sum()}"
                                                          for t in ("bright", "faint", "secondary")))
    X.to_csv(os.path.join(a.out, f"survivors_{a.zone}.csv"), index=False)
    open(os.path.join(a.out, f"select_{a.zone}.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main()

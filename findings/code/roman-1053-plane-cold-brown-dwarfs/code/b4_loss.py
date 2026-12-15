"""How many real point sources does the B4 rule (amendment A9) remove? B4 rejects a source if its F184 catalogue
entry is flagged is_extended in EITHER visit. Sample, in every cell of the program (passes.csv, including cells later
excluded by calibration): F129 sources that are isolated (no other F129 source within 0.5 arcsec, as in amendment A5),
not flagged extended in F129, S/N >= 10 in F129, with an F184 match within 0.15 arcsec, in both the reference and
second visit (matched between visits within 0.15 arcsec). Loss = fraction with F184 is_extended in either visit, per
1-mag F129 bin over 16-22.5 (reference-visit catalogue magnitudes, AB zero point 31.4), for all cells and for the
294p21 sky cells.

Usage: python -I b4_loss.py <cats dir>/<pid> <sel dir> <out json>
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

BINS = [16, 17, 18, 19, 20, 21, 22.5]
COLS = ["ra", "dec", "ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "is_extended"]


def read(p):
    t = pq.read_table(p, columns=COLS).to_pandas()
    t["ra_u"] = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
    t["dec_u"] = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
    return t[np.isfinite(t.ra_u) & np.isfinite(t.dec_u)].reset_index(drop=True)


def one_visit(cdir, cell, v129, v184, ra0, dec0):
    a, b = read(cdir / cell / f"{v129}_f129.parquet"), read(cdir / cell / f"{v184}_f184.parquet")
    k = np.cos(np.radians(dec0)) * 3600
    pa = np.c_[(a.ra_u - ra0) * k, (a.dec_u - dec0) * 3600]
    pb = np.c_[(b.ra_u - ra0) * k, (b.dec_u - dec0) * 3600]
    iso = np.array([len(x) for x in cKDTree(pa).query_ball_point(pa, 0.5)]) == 1
    d, j = cKDTree(pb).query(pa, k=1)
    j = np.where(np.isfinite(d), j, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        sn = (a.psf_flux / a.psf_flux_err).values
        m = np.where(a.psf_flux > 0, 31.4 - 2.5 * np.log10(a.psf_flux.clip(lower=1e-9)), np.nan)
    ok = iso & ~a.is_extended.astype(bool).values & (sn >= 10) & (a.psf_flux.values > 0) & (d <= 0.15)
    return pa[ok], m[ok], b.is_extended.astype(bool).values[j][ok]


def cell_counts(args):
    cdir, r = args
    try:
        t = pq.read_table(cdir / r["cell"] / f"{r['ref_f129']}_f129.parquet", columns=["ra", "dec"]).to_pandas()
        ra0, dec0 = float(t.ra.median()), float(t.dec.median())
        pA, mA, eA = one_visit(cdir, r["cell"], r["ref_f129"], r["ref_f184"], ra0, dec0)
        pB, _, eB = one_visit(cdir, r["cell"], r["sec_f129"], r["sec_f184"], ra0, dec0)
    except Exception as e:  # missing visit files: report, do not hide
        return r["cell"], None, f"{type(e).__name__}: {e}"[:200]
    if not len(pA) or not len(pB):
        return r["cell"], np.zeros((len(BINS) - 1, 2), int), None
    d, j = cKDTree(pB).query(pA, k=1)
    both = d <= 0.15
    lost = eA[both] | eB[j[both]]
    m = mA[both]
    out = np.zeros((len(BINS) - 1, 2), int)
    for i in range(len(BINS) - 1):
        s = (m >= BINS[i]) & (m < BINS[i + 1])
        out[i] = [int(s.sum()), int((lost & s).sum())]
    return r["cell"], out, None


def summary(tot):
    frac = [round(l / n, 4) if n else None for n, l in tot]
    n, l = tot.sum(axis=0)
    return {"bins_f129": [f"{BINS[i]}-{BINS[i + 1]}" for i in range(len(BINS) - 1)], "n": tot[:, 0].tolist(),
            "lost": tot[:, 1].tolist(), "loss_frac": frac, "loss_min": min(f for f in frac if f is not None),
            "loss_max": max(f for f in frac if f is not None), "loss_all": round(l / n, 4), "n_all": int(n)}


def main():
    cdir, sel, outp = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    P = pd.read_csv(sel / "passes.csv", dtype=str)
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(cell_counts, [(cdir, r) for r in P.to_dict("records")], chunksize=8))
    errs = {c: e for c, _, e in res if e}
    good = [(c, o) for c, o, e in res if o is not None]
    allt = sum(o for _, o in good)
    reg = sum(o for c, o in good if c.startswith("294p21"))
    out = {"cells_total": len(P), "cells_used": len(good), "cells_failed": errs,
           "cells_294p21": sum(1 for c, _ in good if c.startswith("294p21")),
           "all_cells": summary(allt), "region_294p21": summary(reg)}
    Path(outp).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

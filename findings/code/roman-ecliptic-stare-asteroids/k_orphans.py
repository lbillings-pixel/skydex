"""Stage 1: strip stationary sources from the dataset-K per-exposure catalogues.

Usage: python -I k_orphans.py <exposures.tsv> <kcat_dir> <out.parquet>

For each detector (no dithering, so the same sky stays on the same detector) a source is called
stationary if it has a counterpart within MATCH arcsec in more than MAXHIT of up to 24 comparison
exposures taken at least MINSEP hours away (12 in the same filter block, 12 in the others).
Everything else ("orphans": movers, cosmic rays, artefacts, marginal detections) is written out.
"""
import csv
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

MATCH, MINSEP, MAXHIT = 0.25, 0.4, 1
VISITS = ("r0108301001001001001", "r0108301002001001001", "r0108301003001001001")
RA0, DEC0 = 303.1875, -19.9726
COLS = ["ra_centroid", "dec_centroid", "x_centroid", "y_centroid", "kron_flux", "kron_flux_err", "aper04_flux",
        "aper04_flux_err", "psf_flux", "segment_flux", "segment_area", "semimajor", "semiminor", "ellipticity",
        "orientation_sky", "fwhm", "is_extended", "warning_flags", "image_flags", "sharpness"]


def gnomonic(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    a0, d0 = math.radians(RA0), math.radians(DEC0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    x = np.cos(d) * np.sin(a - a0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    return np.degrees(x) * 3600, np.degrees(y) * 3600  # arcsec, x east, y north


def main():
    exp_tsv, kdir, outp = sys.argv[1:4]
    rows = [r for r in csv.DictReader(open(exp_tsv, encoding="utf-8"), delimiter="\t") if r["visit"] in VISITS]
    rows.sort(key=lambda r: r["start"])
    t0 = pd.Timestamp(rows[0]["start"])
    meta = []
    for k, r in enumerate(rows):
        mid = (pd.Timestamp(r["start"]) - t0).total_seconds() + float(r["exptime"]) / 2
        meta.append(dict(iexp=k, visit=r["visit"], exp=r["exp"], filt=r["filt"], block=VISITS.index(r["visit"]),
                         t_h=mid / 3600, start=r["start"], exptime=float(r["exptime"])))
    meta = pd.DataFrame(meta)
    meta.to_csv(os.path.join(os.path.dirname(outp), "k_exposures.csv"), index=False)
    print("exposures", len(meta), "blocks", meta.groupby("block").t_h.agg(["min", "max", "count"]).round(2).to_dict("index"))
    out, nsrc = [], 0
    for det in [f"wfi{i:02d}" for i in range(1, 19)]:
        cats = []
        for m in meta.itertuples():
            p = os.path.join(kdir, f"{m.visit}_{m.exp}_{det}_{m.filt}_cat.parquet")
            df = pd.read_parquet(p, columns=COLS)
            df = df[np.isfinite(df.ra_centroid) & np.isfinite(df.dec_centroid)].reset_index(drop=True)
            df["x"], df["y"] = gnomonic(df.ra_centroid.values, df.dec_centroid.values)
            cats.append(df)
        trees = [cKDTree(c[["x", "y"]].values) for c in cats]
        nsrc += sum(len(c) for c in cats)
        t = meta.t_h.values
        blk = meta.block.values
        norph = 0
        for i, c in enumerate(cats):
            far = np.where(np.abs(t - t[i]) >= MINSEP)[0]
            same = far[blk[far] == blk[i]]
            other = far[blk[far] != blk[i]]
            pick = np.concatenate([same[np.linspace(0, len(same) - 1, min(12, len(same))).astype(int)] if len(same) else same,
                                   other[np.linspace(0, len(other) - 1, min(12, len(other))).astype(int)]])
            hits = np.zeros(len(c), int)
            pts = c[["x", "y"]].values
            for j in pick:
                d, _ = trees[j].query(pts, distance_upper_bound=MATCH)
                hits += np.isfinite(d)
            o = c[hits <= MAXHIT].copy()
            o["nstat"] = hits[hits <= MAXHIT]
            o["iexp"] = i
            o["det"] = int(det[3:])
            out.append(o)
            norph += len(o)
        print(det, "sources", sum(len(c) for c in cats), "orphans", norph, flush=True)
    O = pd.concat(out, ignore_index=True)
    O = O.merge(meta[["iexp", "t_h", "block", "filt"]], on="iexp")
    O.to_parquet(outp)
    print("total sources", nsrc, "orphans", len(O))


if __name__ == "__main__":
    main()

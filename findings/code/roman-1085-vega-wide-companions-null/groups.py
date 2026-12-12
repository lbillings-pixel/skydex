"""Build per-filter detection tables and linked groups (pre-registration §3). Shared by the development checks and the
search. No colours are computed here.

Outputs (data/groups/):
  det_<flt>.parquet    one row per detection: x, y (arcsec, tangent plane at Vega), mag (PSF AB), fi (exposure x
                       detector index into foot_<flt>.csv), is_extended, psf_flags, g (group id)
  grp_<flt>.parquet    one row per group: x, y, r_arcmin, mag (median), ndet, ncov, nvega, frac_ext, psf_flags_med
  foot_<flt>.csv       the exposure x detector rows used, with on_vega_det and vega_det (detector holding Vega)
  cover_<flt>.npz      sparse coverage: for each group, the covering exposure x detector indices

Usage: uv run --no-sync python tools/groups.py <flt> outputs/phaseA/footprints.csv data/cats data/groups
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from matplotlib.path import Path
from scipy.sparse import coo_matrix, csr_matrix, save_npz
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, tangent, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

LINK = 0.25


def main():
    flt, fp, cdir, odir = sys.argv[1:5]
    os.makedirs(odir, exist_ok=True)
    vra, vdec = vega_at(EPOCH)
    allf = pd.read_csv(fp)
    vdet = dict(zip(allf[allf.vega_on_det == 1].visit, allf[allf.vega_on_det == 1].det))
    f = allf[allf.filt == flt].copy()
    f["name"] = f.visit + "_" + f.exp.astype(str).str.zfill(4) + "_" + f.det + "_" + f.filt + "_cat.parquet"
    man = pd.read_csv(os.path.join(cdir, "_manifest.csv"))
    f = f[f.name.isin(set(man[man.set == "near"].name))].reset_index(drop=True)
    f["vega_det"] = f.visit.map(vdet)
    f["on_vega_det"] = f.vega_det == f.det
    f.to_csv(os.path.join(odir, f"foot_{flt}.csv"), index=False)
    dets = []
    for i, r in f.iterrows():
        t = pq.read_table(os.path.join(cdir, r["name"]), columns=["ra_psf", "dec_psf", "ra", "dec", "psf_flux",
                                                                  "is_extended", "psf_flags"]).to_pandas()
        ra = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
        de = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
        x, y = tp(ra.values, de.values, vra, vdec)
        mag = np.where(t.psf_flux > 0, -2.5 * np.log10(np.clip(t.psf_flux, 1e-9, None)) + 31.4, np.nan)
        dets.append(pd.DataFrame(dict(x=x, y=y, mag=mag, fi=i, is_extended=t.is_extended.values,
                                      psf_flags=t.psf_flags.values)))
    D = pd.concat(dets, ignore_index=True)
    D = D[np.isfinite(D.x)].reset_index(drop=True)
    pairs = cKDTree(D[["x", "y"]].values).query_pairs(LINK, output_type="ndarray")
    n = len(D)
    _, lab = connected_components(coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)),
                                  directed=False)
    D["g"] = lab
    D["vega_det"] = f.vega_det.values[D.fi.values]
    G = D.groupby("g").agg(x=("x", "median"), y=("y", "median"), mag=("mag", "median"), ndet=("fi", "nunique"),
                           nvega=("vega_det", "nunique"), frac_ext=("is_extended", "mean"),
                           psf_flags_med=("psf_flags", "median"))
    G["r_arcmin"] = np.hypot(G.x, G.y) / 60
    P = G[["x", "y"]].values
    rows, cols = [], []
    for i, r in f.iterrows():
        v = [float(s) for s in r.s_region.split()]
        poly = np.array([tangent(v[k], v[k + 1], vra, vdec) for k in range(0, len(v), 2)]) * 3600
        inside = np.where(Path(poly).contains_points(P))[0]
        rows.append(inside)
        cols.append(np.full(len(inside), i))
    rr, cc = np.concatenate(rows), np.concatenate(cols)
    cov = csr_matrix((np.ones(len(rr), bool), (rr, cc)), shape=(len(G), len(f)))
    G["ncov"] = np.asarray(cov.sum(1)).ravel()
    save_npz(os.path.join(odir, f"cover_{flt}.npz"), cov)
    D.to_parquet(os.path.join(odir, f"det_{flt}.parquet"))
    G.reset_index().to_parquet(os.path.join(odir, f"grp_{flt}.parquet"))
    print(f"{flt}: {len(f)} exposure-detectors, {len(D)} detections, {len(G)} groups")


if __name__ == "__main__":
    main()

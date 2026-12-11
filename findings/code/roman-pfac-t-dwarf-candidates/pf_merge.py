"""Merge the per-visit PFAC skycell catalogues of one or more skycells into per-source tables.

Per skycell:
  1. Friends-of-friends link of every detection (all visits, all filters) on the tangent plane, link length LINK.
  2. Per-visit zero-point tie per filter: offset = median(m_visit - m_ref) over bright, unflagged, compact detections, where
     m_ref is the source's median magnitude over that filter's visits (needs >= 2 visits in the filter; >= 15 sources).
  3. Per source and filter, inverse-variance weighted mean PSF flux (after the tie), n visits, n dates, chi2 of the visits
     about the mean (for the later error calibration), median F158 shape (fluxfrac_radius_50, sharpness, is_extended).
Outputs <outdir>/<cell>.parquet (sources), <outdir>/<cell>_zp.csv (per-visit offsets) and <outdir>/<cell>_det.parquet
(detections with source id, tied flux and error, for the error calibration and the per-visit checks).

Usage: python -I pf_merge.py <outdir> <cell.parquet> [<cell.parquet> ...]
"""
import os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

LINK = 0.10       # arcsec
ZP = 31.4         # AB mag of 1 nJy
BANDS = ["f087", "f106", "f129", "f158", "f184"]


def merge(path, outdir):
    cell = os.path.basename(path)[:-8]
    d = pd.read_parquet(path)
    if KEEP is not None:  # amendment A9: keep only catalogues of the given romancal version (per skycell, visit, filter)
        ok = pd.Series(list(zip(d.visit.astype("int64"), d["filter"]))).isin(KEEP.get(cell, set())).values
        nver[cell] = (int((~ok).sum()), int(len(ok)))
        d = d[ok]
    d = d[np.isfinite(d.psf_flux) & np.isfinite(d.psf_flux_err) & (d.psf_flux_err > 0) & np.isfinite(d.ra) & np.isfinite(d.dec)].copy()
    # amendment A1 (2026-12-10, pre-inspection): flagged detections are dropped before averaging (bit meanings are not
    # documented in the catalogue metadata), instead of vetoing the whole source
    nflag = int(((d.psf_flags != 0) | (d.warning_flags != 0)).sum())
    d = d[(d.psf_flags == 0) & (d.warning_flags == 0)].copy()
    ra0, de0 = np.median(d.ra), np.median(d.dec)
    x = (d.ra.values - ra0) * np.cos(np.radians(de0)) * 3600
    y = (d.dec.values - de0) * 3600
    pairs = cKDTree(np.c_[x, y]).query_pairs(LINK, output_type="ndarray")
    n = len(d)
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    d["sid"] = lab
    d["date"] = d.time_mean.str[:10]
    d["snr"] = d.psf_flux / d.psf_flux_err
    d["m"] = np.where(d.psf_flux > 0, ZP - 2.5 * np.log10(np.clip(d.psf_flux, 1e-9, None)), np.nan)
    # a source appearing twice in one visit (FoF chaining) -> keep the brighter row only
    d = d.sort_values("psf_flux", ascending=False).drop_duplicates(["sid", "visit", "filter"])

    zrows = []
    d["zp_off"] = 0.0
    for b in BANDS:
        s = d[d["filter"] == b]
        if s.visit.nunique() < 2:
            for v in s.visit.unique():
                zrows.append(dict(cell=cell, filter=b, visit=v, off=0.0, n=0, note="single visit"))
            continue
        good = s[(s.snr > 30) & (s.psf_flags == 0) & (s.warning_flags == 0) & (s.fluxfrac_radius_50 < 0.15)]
        ref = good.groupby("sid").m.median()
        nv = good.groupby("sid").visit.nunique()
        ref = ref[nv >= 2]
        for v, gv in good.groupby("visit"):
            gv = gv[gv.sid.isin(ref.index)]
            dm = gv.m.values - ref.loc[gv.sid].values
            off = float(np.median(dm)) if len(dm) >= 15 else 0.0
            zrows.append(dict(cell=cell, filter=b, visit=v, off=off, n=len(dm),
                              mad=float(1.4826 * np.median(np.abs(dm - off))) if len(dm) else np.nan,
                              note="" if len(dm) >= 15 else "too few; not applied"))
            d.loc[(d["filter"] == b) & (d.visit == v), "zp_off"] = off
    d["fc"] = d.psf_flux * 10 ** (0.4 * d.zp_off)
    d["ec"] = d.psf_flux_err * 10 ** (0.4 * d.zp_off)
    d["w"] = 1 / d.ec ** 2

    out = d.groupby("sid").agg(ra=("ra", "median"), dec=("dec", "median"), ndet=("label", "size"),
                               nvis_all=("visit", "nunique"), flagged=("warning_flags", "max"))
    for b in BANDS:
        s = d[d["filter"] == b]
        if s.empty:
            continue
        gb = s.groupby("sid")
        sw = gb.w.sum()
        mean = (s.fc * s.w).groupby(s.sid).sum() / sw
        s = s.assign(mu=mean.loc[s.sid].values)
        chi2 = ((s.fc - s.mu) ** 2 * s.w).groupby(s.sid).sum()
        out[f"f_{b}"] = mean
        out[f"e_{b}"] = 1 / np.sqrt(sw)
        out[f"n_{b}"] = gb.size()
        out[f"nd_{b}"] = gb.date.nunique()
        out[f"chi2_{b}"] = chi2
        out[f"maxsnr_{b}"] = gb.snr.max()
        out[f"psfflag_{b}"] = gb.psf_flags.max()
        out[f"fmin_{b}"] = gb.fc.min()
        out[f"fmax_{b}"] = gb.fc.max()
    s = d[d["filter"] == "f158"].groupby("sid")
    out["r50_158"] = s.fluxfrac_radius_50.median()
    out["sharp_158"] = s.sharpness.median()
    out["ext_158"] = s.is_extended.mean()
    out["c24_158"] = (s.aper02_flux.median() / s.aper04_flux.median())
    out["cell"] = cell
    out.reset_index().to_parquet(os.path.join(outdir, cell + ".parquet"), index=False)
    d[["sid", "filter", "visit", "date", "fc", "ec", "psf_flags", "warning_flags", "fluxfrac_radius_50", "x_psf", "y_psf"]].to_parquet(
        os.path.join(outdir, cell + "_det.parquet"), index=False)
    zrows.append(dict(cell=cell, filter="all", visit="flagged_detections_dropped", off=0.0, n=nflag, note=""))
    pd.DataFrame(zrows).to_csv(os.path.join(outdir, cell + "_zp.csv"), index=False)
    return len(out)


KEEP, nver = None, {}
if os.environ.get("PF_VERSION"):  # e.g. PF_VERSION=1.2 PF_FOOTERS=pf/footers.csv (amendment A9)
    _F = pd.read_csv(os.environ["PF_FOOTERS"])
    _F = _F[_F.romancal.astype(str).str.startswith(os.environ["PF_VERSION"])]
    KEEP = {c: set(zip(g.visit.astype("int64"), g["filter"])) for c, g in _F.groupby("skycell")}

if __name__ == "__main__":
    outdir = sys.argv[1]
    os.makedirs(outdir, exist_ok=True)
    for p in sys.argv[2:]:
        cell = os.path.basename(p)[:-8]
        if os.path.exists(os.path.join(outdir, cell + ".parquet")):
            continue
        if KEEP is not None and cell not in KEEP:
            print(cell, "no catalogue of romancal", os.environ["PF_VERSION"], "- skipped", flush=True)
            continue
        print(cell, merge(p, outdir), *(["dropped other-version detections %d of %d" % nver[cell]] if cell in nver else []), flush=True)

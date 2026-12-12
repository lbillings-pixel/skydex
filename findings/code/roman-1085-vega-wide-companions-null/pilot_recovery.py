"""Phase B4 pilot: empirical single-exposure completeness and artefact rate near Vega, one filter at a time.

No colours and no candidate selection: real sources are used as their own injections.
1. All detections from the near-zone L4 catalogues of one filter (data/cats, set 'near') are put in the tangent plane at
   Vega (arcsec) and linked across exposures (friends-of-friends, 0.25 arcsec).
2. For every group and every exposure x detector whose footprint contains it, leave-one-out: the group counts as real
   for that exposure if it is detected in >= 3 OTHER exposures. Its magnitude is the median PSF AB of those others.
   It is recovered if it is detected in this exposure.
3. Recovery fraction is tabulated by magnitude, separation from Vega and whether Vega is on the same detector.
4. Artefact proxy: detections whose group has a single member although >= 6 exposures cover the position, per
   exposure-detector and arcmin^2, against separation and Vega-detector status.
Footprints are the s_region polygons (chip edges and masked pixels inside a chip are not removed, so recovery is a
lower bound where bad pixels matter).

Usage: uv run --no-sync python tools/pilot_recovery.py <filter> outputs/phaseA/footprints.csv data/cats outputs/phaseB
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from matplotlib.path import Path
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, tangent, vega_at  # noqa: E402

LINK = 0.25  # arcsec
MAGBINS = np.arange(18.0, 27.01, 0.5)
SEPBINS = np.array([1, 2, 3, 5, 7.5, 10, 12.5, 15])  # arcmin


def tp(ra, dec, ra0, dec0):
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    x = np.cos(d) * np.sin(a - a0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    return np.degrees(x) * 3600, np.degrees(y) * 3600


def main():
    flt, fp, cdir, outdir = sys.argv[1:5]
    vra, vdec = vega_at(EPOCH)
    f = pd.read_csv(fp)
    f = f[f.filt == flt].copy()
    f["name"] = f.visit + "_" + f.exp.astype(str).str.zfill(4) + "_" + f.det + "_" + f.filt + "_cat.parquet"
    man = pd.read_csv(os.path.join(cdir, "_manifest.csv"))
    near = set(man[man.set == "near"].name)
    f = f[f.name.isin(near)].reset_index(drop=True)
    vega_det = {v: d for v, d in zip(f.visit, f.det) if False}
    allf = pd.read_csv(fp)
    vega_det = dict(zip(allf[allf.vega_on_det == 1].visit, allf[allf.vega_on_det == 1].det))
    dets = []
    for i, r in f.iterrows():
        t = pq.read_table(os.path.join(cdir, r["name"]), columns=["ra_psf", "dec_psf", "ra", "dec", "psf_flux"]).to_pandas()
        ra = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
        de = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
        x, y = tp(ra.values, de.values, vra, vdec)
        mag = np.where(t.psf_flux > 0, -2.5 * np.log10(np.clip(t.psf_flux, 1e-9, None)) + 31.4, np.nan)
        dets.append(pd.DataFrame(dict(x=x, y=y, mag=mag, fi=i)))
    D = pd.concat(dets, ignore_index=True)
    D = D[np.isfinite(D.x)]
    tree = cKDTree(D[["x", "y"]].values)
    pairs = tree.query_pairs(LINK, output_type="ndarray")
    n = len(D)
    A = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, lab = connected_components(A, directed=False)
    D["g"] = lab
    G = D.groupby("g").agg(x=("x", "median"), y=("y", "median"), ndet=("fi", "nunique"))
    G["r_arcmin"] = np.hypot(G.x, G.y) / 60
    # coverage: which exposure-detectors contain each group
    P = G[["x", "y"]].values
    cover = np.zeros((len(G), len(f)), bool)
    for i, r in f.iterrows():
        v = [float(s) for s in r.s_region.split()]
        poly = [tangent(v[k], v[k + 1], vra, vdec) for k in range(0, len(v), 2)]
        cover[:, i] = Path(np.array(poly) * 3600).contains_points(P)
    G["ncov"] = cover.sum(1)
    det_in = np.zeros_like(cover)
    gi = pd.Index(G.index).get_indexer(D.g)
    det_in[gi, D.fi.values] = True
    gmag = D.groupby("g").mag.apply(list)
    gfi = D.groupby("g").fi.apply(list)
    on_vega = np.array([vega_det.get(v) == d for v, d in zip(f.visit, f.det)])
    rows = []
    for k, (g, row) in enumerate(G.iterrows()):
        if row.ndet < 3:
            continue
        mags = np.array(gmag[g])
        fis = np.array(gfi[g])
        for i in np.where(cover[k])[0]:
            others = mags[(fis != i) & np.isfinite(mags)]
            if len(set(fis[fis != i])) < 3:
                continue
            rows.append((np.median(others), row.r_arcmin, on_vega[i], det_in[k, i]))
    R = pd.DataFrame(rows, columns=["mag", "r", "on_vega_det", "rec"])
    R["mbin"] = pd.cut(R.mag, MAGBINS)
    R["rbin"] = pd.cut(R.r, SEPBINS)
    tab = R.groupby(["on_vega_det", "rbin", "mbin"], observed=True).rec.agg(["mean", "size"]).reset_index()
    tab.to_csv(os.path.join(outdir, f"recovery_{flt}.csv"), index=False)
    # 50% and 90% single-exposure completeness magnitude per (on_vega, rbin)
    summ = []
    for (ov, rb), t in tab.groupby(["on_vega_det", "rbin"], observed=True):
        t = t[t["size"] >= 30]
        mids = np.array([b.mid for b in t.mbin])
        fr = t["mean"].values

        def cross(level):
            ok = np.where(fr >= level)[0]
            return float(mids[ok[-1]] + 0.25) if len(ok) else np.nan
        summ.append(dict(on_vega_det=ov, rbin=str(rb), m90=cross(0.9), m50=cross(0.5), n=int(t["size"].sum())))
    S = pd.DataFrame(summ)
    # artefact proxy
    Gs = G[(G.ndet == 1) & (G.ncov >= 6)]
    single_fi = D[D.g.isin(Gs.index)].fi
    art = []
    area_per = {}
    for i, r in f.iterrows():
        art.append(dict(fi=i, on_vega_det=on_vega[i], n_single=int((single_fi == i).sum())))
    A2 = pd.DataFrame(art)
    Dsingle = D[D.g.isin(Gs.index)].copy()
    Dsingle["r"] = np.hypot(Dsingle.x, Dsingle.y) / 60
    Dsingle["on_vega_det"] = on_vega[Dsingle.fi.values]
    Dsingle["rbin"] = pd.cut(Dsingle.r, SEPBINS)
    sp = Dsingle.groupby(["on_vega_det", "rbin"], observed=True).size().rename("n_single_dets").reset_index()
    sp.to_csv(os.path.join(outdir, f"singles_{flt}.csv"), index=False)
    S.to_csv(os.path.join(outdir, f"recovery_summary_{flt}.csv"), index=False)
    print(f"{flt}: exposure-detectors {len(f)}, detections {len(D)}, groups {len(G)}, groups ndet>=3 {(G.ndet >= 3).sum()}")
    print("single-exposure completeness (leave-one-out, real sources):")
    print(S.to_string(index=False))
    print("single-member groups with >= 6 covering exposures (artefact proxy), detections per bin:")
    print(sp.to_string(index=False))


if __name__ == "__main__":
    main()

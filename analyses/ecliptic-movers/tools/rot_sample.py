"""Freeze the rotation-light-curve sample from track geometry alone (no flux is read).

Pre-registration support (docs/04_prereg_rotation.md). For each of the 188 published tracks
(roman-ecliptic-stare-asteroids) it uses only the old track fits (catalogue centroids) and the detector
footprint to compute:
- per exposure: predicted position, its 1-sigma error from the fit covariance, and whether the object is on
  a detector (>= 3" inside the edge);
- per filter block: epochs on a detector, epochs where the old fit's error is < 0.3 px (0.033"), and the
  usable span; an upper bound (all on-detector epochs, i.e. after the planned astrometric refit);
- per (block, detector) segment: on-detector epochs and their span (the unit of the selection rule);
- per detector the motion in pixels per hour, from the catalogue pixel centroids, and the frequency at which
  pixel phase aliases at the 309.76 s cadence. Information only: track curvature moves it by 1-2 cycles/h
  within a block, so the pre-registration uses a sub-pixel-phase regression instead of a frequency veto;
- the list of (exposure, detector) L2 files needed and their volume.

No photometry, no per-epoch flux and no light curve is read or computed here.

Usage: python -I rot_sample.py <k work dir: real_objects.parquet, real_object_members.parquet, k_exposures.csv>
                               <published_catalog.csv> <outputs/phaseB> <out dir>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.path import Path as MPath

# frame of the old track fits (k_phot2.py / linker): gnomonic arcsec about this point
RA0_OLD, DEC0_OLD = 303.1875, -19.9726
# frame of the Phase B footprint (known_objects.py)
RA0_FP, DEC0_FP = 303.122787, -19.925675
PIX = 0.11
SIG_MAX = 0.3 * PIX            # 0.033": old-fit position error allowed for an epoch (before the refit)
EDGE = 3.0                     # arcsec inside the detector edge
CADENCE_H = 309.76 / 3600     # measured spacing within each block (k_exposures.csv)
MB_PER_CAL = 214.0


def ungnom(x, y, ra0, dec0):
    xi, eta = np.radians(np.asarray(x) / 3600), np.radians(np.asarray(y) / 3600)
    a0, d0 = np.radians(ra0), np.radians(dec0)
    den = np.cos(d0) - eta * np.sin(d0)
    ra = a0 + np.arctan2(xi, den)
    dec = np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))
    return np.degrees(ra) % 360, np.degrees(dec)


def gnom(ra, dec, ra0, dec0):
    a, d, a0, d0 = map(np.radians, (np.asarray(ra, float), np.asarray(dec, float), ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600)


def alias_freq(v_px_h):
    """Apparent frequency (cycles/h) of pixel phase frac(x0 + v t) sampled every CADENCE_H."""
    c = v_px_h * CADENCE_H
    return abs(c - np.round(c)) / CADENCE_H


def main():
    kdir, pub, phb, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    O = pd.read_parquet(kdir / "real_objects.parquet")
    M = pd.read_parquet(kdir / "real_object_members.parquet")
    E = pd.read_csv(kdir / "k_exposures.csv")
    P = pd.read_csv(pub)
    fp = {int(k): MPath(np.array(v)) for k, v in json.load(open(phb / "footprint_gnomonic_arcsec.json")).items()}
    blocks = {b: (g.t_h.min(), g.t_h.max()) for b, g in E.groupby("block")}
    pub_ids = set(P.oid)

    rows, eprow, vetoes, need = [], [], [], set()
    for o in O.itertuples():
        m = M[M.oid == o.oid]
        t0 = m.t_h.mean()
        deg = int(o.deg)
        V = np.vander(m.t_h.values - t0, deg + 1)
        cov = np.linalg.inv(V.T @ V)
        cx, cy = np.polyfit(m.t_h.values - t0, m.x.values, deg), np.polyfit(m.t_h.values - t0, m.y.values, deg)
        # per-coordinate residual scatter (conservative: the 2-D rms as each coordinate's sigma)
        s = float(o.rms)
        A = np.vander(E.t_h.values - t0, deg + 1)
        sig = s * np.sqrt(np.einsum("ij,jk,ik->i", A, cov, A))
        x, y = np.polyval(cx, E.t_h.values - t0), np.polyval(cy, E.t_h.values - t0)
        ra, dec = ungnom(x, y, RA0_OLD, DEC0_OLD)
        gx, gy = gnom(ra, dec, RA0_FP, DEC0_FP)
        det = np.zeros(len(E), int)
        for d, poly in fp.items():
            inside = np.ones(len(E), bool)
            for ox, oy in ((EDGE, 0), (-EDGE, 0), (0, EDGE), (0, -EDGE)):
                inside &= poly.contains_points(np.c_[gx + ox, gy + oy])
            det[inside & (det == 0)] = d
        on = det > 0
        ok = on & (sig < SIG_MAX)
        for i in np.where(on)[0]:
            eprow.append((o.oid, int(E.iexp[i]), int(E.block[i]), int(det[i]), float(sig[i])))
            need.add((int(E.iexp[i]), int(det[i])))
        r = {"oid": o.oid, "in_published": o.oid in pub_ids, "deg": deg, "rate": float(o.rate), "fit_rms": s,
             "n_det": int(o.n), "t_first": float(o.t_first), "t_last": float(o.t_last)}
        segs = pd.DataFrame({"block": E.block.values[on], "det": det[on], "t": E.t_h.values[on]})
        sg = segs.groupby(["block", "det"]).t.agg(["size", "min", "max"])
        sg["span"] = sg["max"] - sg["min"]
        r["best_segment_n_on"] = int(sg["size"].max()) if len(sg) else 0
        r["best_segment_span_on"] = float(sg.loc[sg["size"].idxmax(), "span"]) if len(sg) else 0.0
        r["n_segments_ge20_ge1p7h"] = int(((sg["size"] >= 20) & (sg.span >= 1.7)).sum())
        for b, (ta, tb) in blocks.items():
            sel = (E.block.values == b)
            for lab, msk in (("on", on), ("ok", ok)):
                tt = E.t_h.values[sel & msk]
                r[f"b{b}_n_{lab}"] = int(len(tt))
                r[f"b{b}_span_{lab}"] = float(tt.max() - tt.min()) if len(tt) else 0.0
        rows.append(r)
        # pixel motion per detector from the catalogue pixel centroids -> pixel-phase alias frequencies
        for d, g in m.groupby("det"):
            if len(g) < 3 or np.ptp(g.t_h) < 0.2:
                continue
            vx = np.polyfit(g.t_h, g.x_centroid, 1)[0]
            vy = np.polyfit(g.t_h, g.y_centroid, 1)[0]
            vetoes.append({"oid": o.oid, "det": int(d), "vx_px_h": float(vx), "vy_px_h": float(vy),
                           "trail_px_per_exposure": float(np.hypot(vx, vy) * 294.1 / 3600),
                           "alias_fx_cyc_h": float(alias_freq(vx)), "alias_fy_cyc_h": float(alias_freq(vy))})

    R = pd.DataFrame(rows)
    nb = [c for c in R.columns if c.endswith("_n_ok")]
    R["best_block_n_ok"] = R[nb].max(axis=1)
    R["best_block_span_ok"] = R[[c.replace("_n_", "_span_") for c in nb]].max(axis=1)
    no = [c for c in R.columns if c.endswith("_n_on")]
    R["best_block_n_on"] = R[no].max(axis=1)
    R["best_block_span_on"] = R[[c.replace("_n_", "_span_") for c in no]].max(axis=1)
    # frozen eligibility for the geometric part of the selection (S/N is applied later, on new photometry)
    R["geom_eligible_oldfit"] = (R.best_block_n_ok >= 20) & (R.best_block_span_ok >= 1.7)
    R["geom_eligible_upper"] = (R.best_block_n_on >= 20) & (R.best_block_span_on >= 1.7)
    R["geom_eligible_segment"] = R.n_segments_ge20_ge1p7h >= 1
    R.to_csv(out / "rot_sample_geometry.csv", index=False, float_format="%.4f")
    pd.DataFrame(eprow, columns=["oid", "iexp", "block", "det", "sig_pos_oldfit_arcsec"]).to_csv(
        out / "rot_epochs_geometry.csv.gz", index=False, float_format="%.4f")
    pd.DataFrame(vetoes).to_csv(out / "rot_pixel_alias_vetoes.csv", index=False, float_format="%.4f")
    N = pd.DataFrame(sorted(need), columns=["iexp", "det"]).merge(E[["iexp", "visit", "exp", "filt"]], on="iexp")
    N.to_csv(out / "rot_needed_l2.csv", index=False)
    summ = {"n_tracks": int(len(R)), "n_in_published": int(R.in_published.sum()),
            "geom_eligible_oldfit": int(R.geom_eligible_oldfit.sum()),
            "geom_eligible_upper": int(R.geom_eligible_upper.sum()),
            "geom_eligible_upper_published": int((R.geom_eligible_upper & R.in_published).sum()),
            "geom_eligible_segment": int(R.geom_eligible_segment.sum()),
            "n_segments_ge20_ge1p7h_counts": R.n_segments_ge20_ge1p7h.value_counts().sort_index().to_dict(),
            "best_block_n_on_quartiles": R.best_block_n_on.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).round(1).to_dict(),
            "n_l2_files": int(len(N)), "volume_GB": round(len(N) * MB_PER_CAL / 1000, 1),
            "trail_px_per_exposure_range": [float(pd.DataFrame(vetoes).trail_px_per_exposure.min()),
                                            float(pd.DataFrame(vetoes).trail_px_per_exposure.max())]}
    json.dump(summ, open(out / "rot_sample_summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()

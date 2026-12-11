"""Rotation pipeline, pass A: difference-image boxes along each track (docs/04_prereg_rotation.md section 3.2).

For one (detector, filter block) at a time: stream every L2 _cal file of that block and detector from S3,
keep data + dumo in memory, delete the file. Then for every listed object with epochs on this detector:
- map its OLD track (catalogue linker fit, gnomonic arcsec) to pixels with a per-exposure cubic polynomial
  fitted to that exposure's catalogue stars;
- reference = pixelwise median of up to 8 same-block exposures, nearest in time, where the object is
  >= trail + 14 px away (at least 5, else the epoch is skipped);
- save a box of (on - reference) around the trail segment (margin 20 px, enough for the refit's <= 4 px
  search and the r = 4 px capsule plus 8-14 px annulus), the reference box, a good-pixel mask and a
  "reference saturated" mask;
- the same for 40 parallel null tracks offset +-30, 50, ..., 410 px (0.11"/px) perpendicular to the sky
  motion, using the same references (same velocity, same displacement rule);
- 8 empty-sky control capsules 24 px around each trail (r = 2, 4 px), measured here on the same difference.
Also one empirical PSF per (detector, block) from bright isolated stars.

No flux of the object is fitted or interpreted here; pass B (rot_phot.py) does the photometry.

Usage: python -I rot_cutouts.py <k work dir> <rotation_prereg dir> <out dir> <tmp dir> <oid,oid,...|all>
                                [det:block,det:block,...]
"""
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
import numpy as np
import pandas as pd
from scipy import ndimage

from romankit import s3

RA0, DEC0 = 303.1875, -19.9726            # frame of the old track fits
PIX = 0.11
EXPT_H = 294.10974 / 3600
MARGIN = 20
R_IN, R_OUT = 8.0, 14.0
BAD = (1 << 0) | (1 << 1) | (1 << 3) | (1 << 11) | (1 << 19) | (1 << 30)   # not JUMP_DET (bit 2): movers are flagged as jumps
SAT = 1 << 1
NULL_OFFSETS = [s * d for d in range(30, 411, 20) for s in (1, -1)]        # 40 offsets, nearest first
CTRL = [(24 * np.cos(a), 24 * np.sin(a)) for a in np.radians(np.arange(22.5, 360, 45))]
PSF_H = 15


def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (np.asarray(ra, float), np.asarray(dec, float), RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600)


def design(x, y, x0, y0, s=300.0):
    u, v = (np.atleast_1d(x) - x0) / s, (np.atleast_1d(y) - y0) / s
    return np.vstack([u ** i * v ** j for i in range(4) for j in range(4 - i)]).T


def capsule(shape, x1, y1, x2, y2):
    """Distance of every pixel of a box to the segment (x1,y1)-(x2,y2) (box coordinates)."""
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    dx, dy = x2 - x1, y2 - y1
    L2 = dx * dx + dy * dy
    t = np.clip(((xx - x1) * dx + (yy - y1) * dy) / L2, 0, 1) if L2 > 0 else 0.0
    return np.hypot(xx - (x1 + t * dx), yy - (y1 + t * dy))


def cap_sums(img, good, d):
    ann = (d >= R_IN) & (d <= R_OUT) & good
    if ann.sum() < 30:
        return None
    bg = np.median(img[ann])
    return [float((img[(d <= r) & good] - bg).sum()) for r in (2, 4)]


class Frame:
    pass


def load_frame(path, row, det):
    fr = Frame()
    fr.iexp, fr.t = int(row.iexp), float(row.t_h)
    with asdf.open(path, lazy_load=False, memmap=False) as f:
        m = f.tree["roman"]
        fr.img = np.asarray(m["data"], np.float32) + np.asarray(m["dumo"], np.float32)
        dq = np.asarray(m["dq"])
        vp = np.asarray(m["var_poisson"], np.float32)
        ph = m["meta"]["photometry"]
        fr.conv = float(ph["conversion_megajanskys"]) * float(ph["pixel_area"]) * 1e15      # nJy per DN/s
    fr.good = ((dq & BAD) == 0) & np.isfinite(fr.img)
    fr.sat = (dq & SAT) != 0
    fr.img[~fr.good] = np.nan
    smp = fr.good[::7, ::7] & (fr.img[::7, ::7] > 0) & (vp[::7, ::7] > 0)
    fr.gt = float(np.median(fr.img[::7, ::7][smp] / vp[::7, ::7][smp]))                    # electrons per (DN/s)
    fr.sky = float(np.nanmedian(fr.img[::16, ::16]))
    cat = s3.read_parquet_columns(s3.l4_cat_key(row.visit, int(row.exp), det, row.filt.upper()),
                                  ["ra_centroid", "dec_centroid", "x_centroid", "y_centroid", "kron_flux", "is_extended",
                                   "psf_flux", "psf_flags", "nn_distance"]).to_pandas()
    st = cat[np.isfinite(cat.ra_centroid) & (cat.kron_flux > 2000)]
    sx, sy = gnom(st.ra_centroid.values, st.dec_centroid.values)
    fr.x0, fr.y0 = float(sx.mean()), float(sy.mean())
    A = design(sx, sy, fr.x0, fr.y0)
    fr.cpx = np.linalg.lstsq(A, st.x_centroid.values, rcond=None)[0]
    fr.cpy = np.linalg.lstsq(A, st.y_centroid.values, rcond=None)[0]
    fr.map_rms_px = float(np.sqrt(np.mean((A @ fr.cpx - st.x_centroid.values) ** 2 + (A @ fr.cpy - st.y_centroid.values) ** 2)))
    fr.px0, fr.py0 = float(st.x_centroid.mean()), float(st.y_centroid.mean())
    B = design(st.x_centroid.values, st.y_centroid.values, fr.px0, fr.py0, s=1000.0)
    fr.cgx = np.linalg.lstsq(B, sx, rcond=None)[0]
    fr.cgy = np.linalg.lstsq(B, sy, rcond=None)[0]
    fr.cat = cat
    return fr


def to_pix(fr, gx, gy):
    D = design(gx, gy, fr.x0, fr.y0)
    return D @ fr.cpx, D @ fr.cpy


PSF_CORE_R, PSF_MAXBAD, PSF_DIL, PSF_MIN = 4.0, 0.03, 2, 20


def _psf_median(stamps, rr):
    with np.errstate(all="ignore"):
        P = np.nanmedian(np.array(stamps), axis=0)
    P[~np.isfinite(P)] = 0.0
    P[rr > 14] = 0.0
    return P / P.sum()


def build_psf(frames):
    """Empirical PSF from bright isolated stars. Fix of 2026-12-11 (post-freeze crash, prereg section 11): a stamp may
    hold flagged (NaN) pixels outside r = 4 px, up to 3% of r <= 13 px; they are filled with 0 for the sub-pixel shift,
    then masked (dilated 2 px) and skipped in a per-pixel nanmedian. Stamps without flagged pixels are treated exactly
    as before. Also returns the PSF of the clean stamps alone (the frozen rule) and their number."""
    stamps, clean = [], []
    yy, xx = np.mgrid[-PSF_H:PSF_H + 1, -PSF_H:PSF_H + 1]
    rr = np.hypot(xx, yy)
    for fr in frames[:6]:
        c = fr.cat
        c = c[(c.psf_flags == 0) & (~c.is_extended.astype(bool)) & (c.nn_distance > 2.5) & (c.psf_flux > 0)]
        m = -2.5 * np.log10(c.psf_flux) + 31.4
        c = c[(m > 18.5) & (m < 21.0)]
        for x, y in zip(c.x_centroid, c.y_centroid):
            xi, yi = int(round(x)), int(round(y))
            if not (PSF_H + 2 <= xi < 4088 - PSF_H - 2 and PSF_H + 2 <= yi < 4088 - PSF_H - 2):
                continue
            st = fr.img[yi - PSF_H:yi + PSF_H + 1, xi - PSF_H:xi + PSF_H + 1].astype(float)
            bad = ~np.isfinite(st)
            if bad[rr <= PSF_CORE_R].any() or bad[rr <= 13].mean() > PSF_MAXBAD:
                continue
            st = st - np.median(st[(rr > 12) & ~bad])
            st = ndimage.shift(np.where(bad, 0.0, st), (yi - y, xi - x), order=3, mode="constant")
            s = st[rr <= 13].sum()
            if bad.any():
                badm = ndimage.shift(ndimage.binary_dilation(bad, iterations=PSF_DIL).astype(float), (yi - y, xi - x), order=1) > 0
                st[badm] = np.nan
            if s > 0:
                stamps.append(st / s)
                if not bad.any():
                    clean.append(st / s)
    if len(stamps) < PSF_MIN:
        raise RuntimeError(f"only {len(stamps)} PSF stamps (< {PSF_MIN})")
    P0 = _psf_median(clean, rr) if clean else np.full_like(rr, np.nan)
    return _psf_median(stamps, rr), len(stamps), P0, len(clean)


def main():
    kdir, pre, out, tmp, which = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5]
    only = None
    if len(sys.argv) > 6:
        only = {tuple(int(v) for v in s.split(":")) for s in sys.argv[6].split(",")}
    out.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)
    E = pd.read_csv(kdir / "k_exposures.csv")
    O = pd.read_parquet(kdir / "real_objects.parquet")
    M = pd.read_parquet(kdir / "real_object_members.parquet")
    G = pd.read_csv(pre / "rot_epochs_geometry.csv.gz")
    if which != "all":
        G = G[G.oid.isin(which.split(","))]
    tracks = {}
    for o in O[O.oid.isin(G.oid.unique())].itertuples():
        m = M[M.oid == o.oid]
        tm = float(m.t_h.mean())
        tracks[o.oid] = (tm, np.polyfit(m.t_h - tm, m.x, int(o.deg)), np.polyfit(m.t_h - tm, m.y, int(o.deg)))
    groups = sorted(set(zip(G.det, G.block)))
    if only:
        groups = [g for g in groups if g in only]
    log = []
    for gi, (det, block) in enumerate(groups):
        done = out / f"seg_d{det:02d}_b{block}.done"
        if done.exists():
            continue
        t0 = time.time()
        Eb = E[E.block == block].sort_values("iexp")
        paths = {r.iexp: tmp / f"{r.visit}_{int(r.exp):04d}_wfi{det:02d}_{r.filt}_cal.asdf" for r in Eb.itertuples()}

        def fetch(r):
            p = paths[r.iexp]
            if not p.exists():
                s3.download(s3.l2_key(r.visit, int(r.exp), det, r.filt.upper(), "cal"), str(p))
            return r

        frames = []
        with ThreadPoolExecutor(4) as ex:
            for r in ex.map(fetch, list(Eb.itertuples())):
                frames.append(load_frame(paths[r.iexp], r, det))
                paths[r.iexp].unlink()
        t_dl = time.time() - t0
        frames.sort(key=lambda f: f.iexp)
        psf, npsf, psf0, npsf0 = build_psf(frames)
        np.save(out / f"psf_d{det:02d}_b{block}.npy", psf)
        np.save(out / f"psffrozenrule_d{det:02d}_b{block}.npy", psf0)      # clean stamps only; not read by pass B
        meta_ep = pd.DataFrame([{"iexp": f.iexp, "t_h": f.t, "conv": f.conv, "gt": f.gt, "sky": f.sky, "map_rms_px": f.map_rms_px,
                                 "x0": f.x0, "y0": f.y0, "px0": f.px0, "py0": f.py0,
                                 "cpx": json.dumps(f.cpx.tolist()), "cpy": json.dumps(f.cpy.tolist()),
                                 "cgx": json.dumps(f.cgx.tolist()), "cgy": json.dumps(f.cgy.tolist())} for f in frames])
        meta_ep.to_csv(out / f"frames_d{det:02d}_b{block}.csv", index=False)
        byexp = {f.iexp: f for f in frames}
        for oid in sorted(G[(G.det == det) & (G.block == block)].oid.unique()):
            tm, cx, cy = tracks[oid]
            eps = sorted(G[(G.oid == oid) & (G.det == det) & (G.block == block)].iexp)
            # sky direction of motion and its perpendicular (gnomonic arcsec)
            vx, vy = np.polyval(np.polyder(cx), 0.0), np.polyval(np.polyder(cy), 0.0)
            nrm = np.array([-vy, vx]) / np.hypot(vx, vy)
            rec = {k: [] for k in ("iexp", "t_h", "nref", "refs", "trail", "x1", "y1", "x2", "y2", "bx", "by",
                                   "diff", "ref", "good", "refsat", "ctrl")}
            S = None
            for ie in eps:
                fr = byexp[ie]
                ta, tb = fr.t - EXPT_H / 2 - tm, fr.t + EXPT_H / 2 - tm
                gx = np.polyval(cx, [ta, tb, fr.t - tm])
                gy = np.polyval(cy, [ta, tb, fr.t - tm])
                px, py = to_pix(fr, gx, gy)
                L = float(np.hypot(px[1] - px[0], py[1] - py[0]))
                # references: object displaced >= L + 14 px (computed in this frame's mapping)
                cand = []
                for f2 in frames:
                    if f2.iexp == ie:
                        continue
                    qx, qy = to_pix(fr, [np.polyval(cx, f2.t - tm)], [np.polyval(cy, f2.t - tm)])
                    if np.hypot(qx[0] - px[2], qy[0] - py[2]) >= L + 14:
                        cand.append((abs(f2.t - fr.t), f2.iexp))
                refs = [i for _, i in sorted(cand)[:8]]
                if len(refs) < 5:
                    continue
                if S is None:
                    S = int(np.ceil(L)) + 2 * MARGIN + 2
                    S += S % 2 == 0
                tr_rows = []
                for k, off in enumerate([0] + NULL_OFFSETS):
                    ox, oy = nrm * off * PIX
                    qx, qy = to_pix(fr, gx[:2] + ox, gy[:2] + oy)
                    xm, ym = (qx[0] + qx[1]) / 2, (qy[0] + qy[1]) / 2
                    bx, by = int(round(xm)) - S // 2, int(round(ym)) - S // 2
                    if bx < 0 or by < 0 or bx + S > 4088 or by + S > 4088:
                        tr_rows.append(None)
                        continue
                    sl = (slice(by, by + S), slice(bx, bx + S))
                    stack = np.stack([byexp[j].img[sl] for j in refs])
                    ngood = np.isfinite(stack).sum(0)
                    with np.errstate(all="ignore"):
                        refm = np.nanmedian(stack, axis=0)
                    refm[ngood < 3] = np.nan
                    on = fr.img[sl]
                    diff = on - refm
                    good = np.isfinite(diff)
                    refsat = np.any(np.stack([byexp[j].sat[sl] for j in refs]), axis=0) | fr.sat[sl]
                    # 8 empty-sky controls (r = 2, 4) on a box around each control capsule
                    cs = []
                    for cxo, cyo in CTRL:
                        X1, Y1, X2, Y2 = qx[0] + cxo, qy[0] + cyo, qx[1] + cxo, qy[1] + cyo
                        cbx, cby = int(min(X1, X2) - R_OUT - 2), int(min(Y1, Y2) - R_OUT - 2)
                        cex, cey = int(max(X1, X2) + R_OUT + 3), int(max(Y1, Y2) + R_OUT + 3)
                        if cbx < 0 or cby < 0 or cex > 4088 or cey > 4088:
                            cs.append([np.nan, np.nan])
                            continue
                        csl = (slice(cby, cey), slice(cbx, cex))
                        cst = np.stack([byexp[j].img[csl] for j in refs])
                        with np.errstate(all="ignore"):
                            cdiff = fr.img[csl] - np.nanmedian(cst, axis=0)
                        cg = np.isfinite(cdiff)
                        d = capsule(cdiff.shape, X1 - cbx, Y1 - cby, X2 - cbx, Y2 - cby)
                        r = cap_sums(np.where(cg, cdiff, 0), cg, d) if (cg[d <= 4].mean() > 0.8) else None
                        cs.append(r if r else [np.nan, np.nan])
                    tr_rows.append((qx[0], qy[0], qx[1], qy[1], bx, by, diff.astype(np.float32), refm.astype(np.float32),
                                    good, refsat, np.array(cs, np.float32)))
                if tr_rows[0] is None:
                    continue
                rec["iexp"].append(ie)
                rec["t_h"].append(fr.t)
                rec["nref"].append(len(refs))
                rec["refs"].append(refs + [-1] * (8 - len(refs)))
                rec["trail"].append(L)
                blank = (np.nan,) * 6
                for key_i, key in enumerate(("x1", "y1", "x2", "y2", "bx", "by")):
                    rec[key].append([t[key_i] if t is not None else np.nan for t in tr_rows])
                z = np.full((S, S), np.nan, np.float32)
                rec["diff"].append(np.stack([t[6] if t is not None else z for t in tr_rows]))
                rec["ref"].append(np.stack([t[7] if t is not None else z for t in tr_rows]))
                rec["good"].append(np.stack([t[8] if t is not None else np.zeros((S, S), bool) for t in tr_rows]))
                rec["refsat"].append(np.stack([t[9] if t is not None else np.zeros((S, S), bool) for t in tr_rows]))
                rec["ctrl"].append(np.stack([t[10] if t is not None else np.full((8, 2), np.nan, np.float32) for t in tr_rows]))
                del blank
            if not rec["iexp"]:
                continue
            np.savez(out / f"box_{oid}_d{det:02d}_b{block}.npz", null_offsets_px=np.array([0] + NULL_OFFSETS),
                     **{k: np.array(v) for k, v in rec.items()})
        log.append({"det": det, "block": block, "n_frames": len(frames), "psf_stars": npsf, "psf_stars_frozen_rule": npsf0, "t_download_s": round(t_dl),
                    "t_total_s": round(time.time() - t0), "map_rms_px_median": float(np.median([f.map_rms_px for f in frames]))})
        print(json.dumps(log[-1]), flush=True)
        del frames, byexp
        done.write_text(json.dumps(log[-1]))


if __name__ == "__main__":
    main()

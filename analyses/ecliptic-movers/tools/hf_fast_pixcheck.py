"""Pixel check of two fast movers from the Hugging Face release (ROMAN-1083E-097, -098) that our linker did not find.

Written 2026-12-12, after the cross-match, before the result was seen. Rule fixed here, in advance:
- track: linear fit of HF's own pixel centroids (x, y against time; the stare has no dithers);
- every L2 _cal exposure of the detector in which the predicted trail midpoint lies >= 40 px inside the chip;
- difference = (data + dumo) minus the pixelwise median of the 8 nearest same-filter exposures in which the
  object is >= 60 px away; bad pixels (rot_cutouts.BAD) masked;
- each difference box is shifted so the trail midpoint is at the centre, and the boxes are averaged with
  inverse-variance weights (variance from each box's robust scatter);
- flux in a capsule along the trail (half-width 3 px), S/N from the robust scatter of the same capsule at
  200 random places in the stacked box, > 12 px from the centre;
- three stacks: HF epochs, the other epochs (not used by HF), all. 12 control tracks: the same motion offset
  +-40, 80, ..., 240 px perpendicular to it (same references rule).
Verdict "real" requires S/N >= 5 in the stack of epochs HF did NOT use, and no control track with S/N >= 5.

Usage: python -I hf_fast_pixcheck.py <hf dir> <k_exposures.csv> <tmp dir> <out dir> <ROMAN-1083E-097,...>
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
import numpy as np
import pandas as pd
from scipy import ndimage

from romankit import s3

BAD = (1 << 0) | (1 << 1) | (1 << 3) | (1 << 11) | (1 << 19) | (1 << 30)
HB = 45            # half box
HW = 3.0           # capsule half-width (px)
EXPT_D = 294.10974 / 86400


def mjd_of(iso):
    return (pd.Timestamp(iso) - pd.Timestamp("1858-11-17")).total_seconds() / 86400.0


def capsule_mask(n, L, ang):
    yy, xx = np.mgrid[:n, :n] - n // 2
    u = xx * np.cos(ang) + yy * np.sin(ang)
    v = -xx * np.sin(ang) + yy * np.cos(ang)
    uc = np.clip(u, -L / 2, L / 2)
    return np.hypot(u - uc, v) <= HW


def cap_flux(img, cx, cy, mask):
    h = mask.shape[0] // 2
    sub = img[cy - h:cy + h + 1, cx - h:cx + h + 1]
    if sub.shape != mask.shape:
        return np.nan
    return float(np.nansum(sub[mask]))


def measure(stack, mask, rng):
    n = stack.shape[0]
    c = n // 2
    f0 = cap_flux(stack, c, c, mask)
    h = mask.shape[0] // 2
    ctl = []
    while len(ctl) < 200:
        x, y = rng.integers(h, n - h, 2)
        if np.hypot(x - c, y - c) > 12:
            v = cap_flux(stack, x, y, mask)
            if np.isfinite(v):
                ctl.append(v)
    ctl = np.array(ctl)
    s = 1.4826 * np.median(np.abs(ctl - np.median(ctl)))
    return f0, s, (f0 - np.median(ctl)) / s


def main():
    hf, ecsv, tmp, out, ids = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5].split(",")
    tmp.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    E = pd.read_csv(ecsv, dtype={"exp": str})
    E["mjd"] = [mjd_of(s) + EXPT_D / 2 for s in E.start]
    ep = pd.read_parquet(hf / "epoch_detections.parquet")
    rows = []
    rng = np.random.default_rng(20261212)
    for oid in ids:
        D = ep[ep.roman_obj_id == oid].sort_values("mjd_mid").copy()
        det = int(D.detector.iloc[0][3:]) if isinstance(D.detector.iloc[0], str) else int(D.detector.iloc[0])
        D["visit"] = D.exp_key.str[:20]
        D["exp"] = D.exp_key.str[21:25]
        t0 = D.mjd_mid.mean()
        px = np.polyfit(D.mjd_mid - t0, D.x_centroid, 1)
        py = np.polyfit(D.mjd_mid - t0, D.y_centroid, 1)
        res = np.hypot(np.polyval(px, D.mjd_mid - t0) - D.x_centroid, np.polyval(py, D.mjd_mid - t0) - D.y_centroid)
        vx, vy = px[0] / 24.0, py[0] / 24.0                       # px per hour
        L = np.hypot(vx, vy) * EXPT_D * 24.0
        ang = np.arctan2(vy, vx)
        print(f"{oid}: det {det}, {len(D)} HF epochs, fit residual median {np.median(res):.2f} px max {res.max():.2f} px, "
              f"motion {vx:.1f},{vy:.1f} px/h, trail {L:.1f} px", flush=True)
        hfkeys = set(zip(D.visit, D.exp))
        offs = [0.0] + [s * k for k in (40, 80, 120, 160, 200, 240) for s in (1, -1)]
        nx, ny = -np.sin(ang), np.cos(ang)
        E2 = E.copy()
        E2["x"] = np.polyval(px, E2.mjd - t0)
        E2["y"] = np.polyval(py, E2.mjd - t0)
        inside = (E2.x > 40 + 240) & (E2.x < 4088 - 40 - 240) & (E2.y > 40 + 240) & (E2.y < 4088 - 40 - 240)
        inside0 = (E2.x > 40) & (E2.x < 4048) & (E2.y > 40) & (E2.y < 4048)
        targets = E2[inside0].copy()
        print(f"  {len(targets)} exposures with the trail on the chip (blocks {sorted(targets.block.unique())}); "
              f"{int(inside.sum())} with every control on it", flush=True)
        mask = capsule_mask(2 * int(L / 2 + HW + 3) + 1, L, ang)
        boxes = {o: {"hf": [], "other": []} for o in offs}
        for blk in sorted(targets.block.unique()):
            Eb = E2[E2.block == blk].sort_values("iexp")
            Tb = targets[targets.block == blk]
            x_lo = int(min(Tb.x.min(), Tb.x.max()) - HB - 260); x_hi = int(max(Tb.x.min(), Tb.x.max()) + HB + 260)
            y_lo = int(min(Tb.y.min(), Tb.y.max()) - HB - 260); y_hi = int(max(Tb.y.min(), Tb.y.max()) + HB + 260)
            x_lo, y_lo = max(x_lo, 0), max(y_lo, 0); x_hi, y_hi = min(x_hi, 4088), min(y_hi, 4088)
            strips = {}

            def fetch(r):
                p = tmp / f"{r.visit}_{r.exp}_wfi{det:02d}_{r.filt}_cal.asdf"
                if not p.exists():
                    s3.download(s3.l2_key(r.visit, int(r.exp), det, r.filt.upper(), "cal"), str(p) + ".part")
                    Path(str(p) + ".part").rename(p)
                return r, p

            with ThreadPoolExecutor(4) as ex:
                fetched = list(ex.map(fetch, list(Eb.itertuples())))
            for r, p in fetched:
                with asdf.open(p, lazy_load=False, memmap=False) as f:
                    m = f.tree["roman"]
                    img = (np.asarray(m["data"], np.float32) + np.asarray(m["dumo"], np.float32))[y_lo:y_hi, x_lo:x_hi].copy()
                    dq = np.asarray(m["dq"])[y_lo:y_hi, x_lo:x_hi]
                img[(dq & BAD) != 0] = np.nan
                strips[r.iexp] = img
                p.unlink()
            print(f"  block {blk}: {len(strips)} frames read, strip {x_hi - x_lo}x{y_hi - y_lo}", flush=True)
            for r in Tb.itertuples():
                far = Eb[np.hypot(Eb.x - r.x, Eb.y - r.y) >= 60].copy()
                far["dt"] = (far.mjd - r.mjd).abs()
                ref_ids = far.sort_values("dt").iexp.values[:8]
                if len(ref_ids) < 5:
                    continue
                ref = np.nanmedian(np.stack([strips[i] for i in ref_ids]), axis=0)
                diff = strips[r.iexp] - ref
                tag = "hf" if (r.visit, r.exp) in hfkeys else "other"
                for o in offs:
                    cx, cy = r.x + o * nx - x_lo, r.y + o * ny - y_lo
                    ix, iy = int(np.floor(cx)), int(np.floor(cy))
                    sub = diff[iy - HB - 1:iy + HB + 2, ix - HB - 1:ix + HB + 2]
                    if sub.shape != (2 * HB + 3, 2 * HB + 3):
                        continue
                    good = np.isfinite(sub)
                    sh = ndimage.shift(np.where(good, sub, 0.0), (-(cy - iy), -(cx - ix)), order=1)
                    gm = ndimage.shift(good.astype(float), (-(cy - iy), -(cx - ix)), order=1) > 0.99
                    sh = np.where(gm, sh, np.nan)[1:-1, 1:-1]
                    sig = 1.4826 * np.nanmedian(np.abs(sh - np.nanmedian(sh)))
                    boxes[o][tag].append((sh, 1.0 / sig ** 2))
        for o in offs:
            for sel in ("hf", "other", "all"):
                B = boxes[o]["hf"] + boxes[o]["other"] if sel == "all" else boxes[o][sel]
                if not B:
                    continue
                arr = np.stack([b for b, _ in B]); w = np.array([w for _, w in B])[:, None, None]
                ww = np.where(np.isfinite(arr), w, 0.0)
                st = np.nansum(np.where(np.isfinite(arr), arr, 0.0) * ww, axis=0) / np.sum(ww, axis=0)
                f0, s, snr = measure(st, mask, rng)
                rows.append({"oid": oid, "offset_px": o, "epochs": sel, "n": len(B), "flux_dn_s": f0, "snr": snr})
                if o == 0:
                    np.save(out / f"{oid}_{sel}_stack.npy", st.astype(np.float32))
        R = pd.DataFrame([r for r in rows if r["oid"] == oid])
        print(R.to_string(index=False), flush=True)
        main_rows = R[R.offset_px == 0].set_index("epochs").snr
        ctl_max = R[(R.offset_px != 0)].snr.abs().max()
        verdict = "real" if main_rows.get("other", 0) >= 5 and ctl_max < 5 else "not shown"
        print(f"  VERDICT {oid}: {verdict} (S/N other-epochs {main_rows.get('other', np.nan):.1f}, "
              f"HF epochs {main_rows.get('hf', np.nan):.1f}, all {main_rows.get('all', np.nan):.1f}; max |control| {ctl_max:.1f})",
              flush=True)
    pd.DataFrame(rows).to_csv(out / "hf_fast_pixcheck.csv", index=False)


if __name__ == "__main__":
    main()

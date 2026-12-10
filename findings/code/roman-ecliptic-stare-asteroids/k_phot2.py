"""Difference-image forced photometry of every tracked object (dataset K has one fixed pointing, no dithers).

Usage: python -I k_phot2.py <out_prefix>

For each detector and filter, every downloaded exposure is paired with every other exposure of the same
detector and filter. The object's capsule aperture (radius 2 and 4 px around the segment it crosses in
294 s) is summed on (on-exposure minus reference exposure), where the reference is an exposure in which
the object is predicted at least trail + 12 px away. Static sources, diffraction spikes and persistence
cancel. Images are data + dumo (dumo holds the flux the ramp fit removed as jumps, which is most of a
mover's flux). The same capsule is also measured at 8 positions 24 px away (empty-sky controls): these
give the true noise and the cosmic-ray hit rate, and, stacked like the real track, a control for the
per-object detection statistic.
"""
import glob
import os
import re
import sys
import warnings

import asdf
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
RA0, DEC0 = 303.1875, -19.9726
R_IN, R_OUT, EXPT, H = 8.0, 14.0, 294.1, 20
OFFS = [(24 * np.cos(np.radians(a)), 24 * np.sin(np.radians(a))) for a in np.arange(22.5, 360, 45)]


def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600)


def design(x, y, x0, y0):
    u, v = (np.atleast_1d(x) - x0) / 300.0, (np.atleast_1d(y) - y0) / 300.0
    return np.vstack([u ** i * v ** j for i in range(4) for j in range(4 - i)]).T


def measure(img, good, x1, y1, x2, y2):
    """Capsule sums (r = 2, 4 px) minus annulus median on img; returns None if too close to the edge."""
    xa, xb = int(min(x1, x2) - R_OUT - 2), int(max(x1, x2) + R_OUT + 3)
    ya, yb = int(min(y1, y2) - R_OUT - 2), int(max(y1, y2) + R_OUT + 3)
    if xa < 4 or ya < 4 or xb > 4084 or yb > 4084:
        return None
    yy, xx = np.mgrid[ya:yb, xa:xb]
    dx, dy = x2 - x1, y2 - y1
    L2 = dx * dx + dy * dy
    t = np.clip(((xx - x1) * dx + (yy - y1) * dy) / L2, 0, 1) if L2 > 0 else 0.0
    d = np.hypot(xx - (x1 + t * dx), yy - (y1 + t * dy))
    sub, g = img[ya:yb, xa:xb], good[ya:yb, xa:xb]
    ann = (d >= R_IN) & (d <= R_OUT) & g
    if ann.sum() < 50:
        return None
    bg = np.median(sub[ann])
    sig = 1.4826 * np.median(np.abs(sub[ann] - bg))
    out = {"sig_pix": float(sig)}
    for r in (2, 4):
        ap = d <= r
        out[f"f{r}"] = float((sub[ap & g] - bg).sum())
        out[f"n{r}"] = int(ap.sum())
        out[f"bad{r}"] = int((ap & ~g).sum())
    return out


def main():
    pre = sys.argv[1]
    E = pd.read_csv("k/k_exposures.csv")
    Ob = pd.read_parquet("k/real_objects.parquet")
    Mem = pd.read_parquet("k/real_object_members.parquet")
    tracks = {}
    for o in Ob.itertuples():
        m = Mem[Mem.oid == o.oid]
        t = m.t_h.values
        tracks[o.oid] = (t.mean(), np.polyfit(t - t.mean(), m.x.values, int(o.deg)), np.polyfit(t - t.mean(), m.y.values, int(o.deg)), t.min(), t.max())
    if len(sys.argv) > 3 and sys.argv[3].startswith("rej:"):
        # control: tracklets the linker made but the acceptance rule refused (not part of any accepted track)
        T = pd.read_parquet("k/real_tracklets.parquet")
        M = pd.read_parquet("k/real_members.parquet")
        T = T[~T.tid.isin(set(Mem.tid)) & (T.n >= 8)].sample(int(sys.argv[3][4:]), random_state=1)
        tracks = {}
        for tid in T.tid:
            m = M[M.tid == tid]
            t = m.t_h.values
            tracks[tid] = (t.mean(), np.polyfit(t - t.mean(), m.x.values, 1), np.polyfit(t - t.mean(), m.y.values, 1), t.min(), t.max())
    files = {}
    for path in sorted(glob.glob("kcal/*_cal.asdf")):
        visit, exp, det, filt = re.match(r"(r\d+)_(\d{4})_wfi(\d\d)_(f\d+)_cal", os.path.basename(path)).groups()
        e = E[(E.visit == visit) & (E.exp == int(exp))].iloc[0]
        files.setdefault((int(det), filt), []).append((int(e.iexp), float(e.t_h), path, visit, exp))
    rows, stars, cuts = [], [], {}
    if len(sys.argv) > 2 and sys.argv[2] != "all":
        files = {k: v for k, v in files.items() if k[0] in [int(d) for d in sys.argv[2].split(",")]}
    for gi, ((det, filt), lst) in enumerate(sorted(files.items())):
        ims = []
        for iexp, t_h, path, visit, exp in lst:
            cat = pd.read_parquet(f"kcat/{visit}_{exp}_wfi{det:02d}_{filt}_cat.parquet", columns=["ra_centroid", "dec_centroid", "x_centroid", "y_centroid", "is_extended", "kron_flux", "warning_flags"])
            cat = cat[np.isfinite(cat.ra_centroid) & (cat.kron_flux > 2000)]
            sx, sy = gnom(cat.ra_centroid.values, cat.dec_centroid.values)
            x0, y0 = sx.mean(), sy.mean()
            A = design(sx, sy, x0, y0)
            cpx = np.linalg.lstsq(A, cat.x_centroid.values, rcond=None)[0]
            cpy = np.linalg.lstsq(A, cat.y_centroid.values, rcond=None)[0]
            with asdf.open(path, lazy_load=True, memmap=False) as af:
                rom = af.tree["roman"]
                tot = np.asarray(rom["data"], dtype=np.float32) + np.asarray(rom["dumo"], dtype=np.float32)
                good = (np.asarray(rom["dq"]) & 1) == 0
                ph = rom["meta"]["photometry"]
                conv = float(ph["conversion_megajanskys"]) * float(ph["pixel_area"]) * 1e15
            good &= np.isfinite(tot)
            tot[~good] = 0.0
            # star aperture fractions relative to catalogue Kron flux
            st = cat[(~cat.is_extended) & (cat.warning_flags == 0) & (cat.kron_flux < 2e5)].head(400)
            r2, r4 = [], []
            for s in st.itertuples():
                m = measure(tot, good, s.x_centroid, s.y_centroid, s.x_centroid, s.y_centroid)
                if m and m["bad4"] == 0 and m["f4"] > 0:
                    r2.append(m["f2"] * conv / s.kron_flux)
                    r4.append(m["f4"] * conv / s.kron_flux)
            stars.append(dict(iexp=iexp, det=det, filt=filt, n=len(r4), f2_over_kron=float(np.median(r2)), f4_over_kron=float(np.median(r4)),
                              f4_over_kron_mad=float(1.4826 * np.median(np.abs(np.array(r4) - np.median(r4))))))
            ims.append(dict(iexp=iexp, t=t_h, tot=tot, good=good, conv=conv, fit=(x0, y0, cpx, cpy)))

        def pix(im, oid, t):
            tm, cx, cy, _, _ = tracks[oid]
            x0, y0, cpx, cpy = im["fit"]
            D = design(np.polyval(cx, t - tm), np.polyval(cy, t - tm), x0, y0)
            return float((D @ cpx)[0]), float((D @ cpy)[0])

        for oid, (tm, cx, cy, tmin, tmax) in tracks.items():
            for i, on in enumerate(ims):
                if not (tmin - 0.15 <= on["t"] <= tmax + 0.15):
                    continue
                x1, y1 = pix(on, oid, on["t"] - EXPT / 7200)
                x2, y2 = pix(on, oid, on["t"] + EXPT / 7200)
                xc, yc = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
                trail = float(np.hypot(x2 - x1, y2 - y1))
                if not (30 < xc < 4058 and 30 < yc < 4058):
                    continue
                for j, ref in enumerate(ims):
                    if j == i:
                        continue
                    xr, yr = pix(on, oid, ref["t"])
                    shift = float(np.hypot(xr - xc, yr - yc))
                    if shift < trail + 12:
                        continue
                    diff = on["tot"] - ref["tot"]
                    g = on["good"] & ref["good"]
                    m = measure(diff, g, x1, y1, x2, y2)
                    if m is None:
                        continue
                    ms = measure(ref["tot"], ref["good"], x1, y1, x2, y2)
                    c = on["conv"]
                    row = dict(oid=oid, det=det, filt=filt, iexp=on["iexp"], iref=ref["iexp"], t_h=on["t"], xc=xc, yc=yc, trail_px=trail, shift_px=shift,
                               f2=m["f2"] * c, f4=m["f4"] * c, sig_pix=m["sig_pix"] * c, n2=m["n2"], n4=m["n4"], bad2=m["bad2"], bad4=m["bad4"],
                               static4=ms["f4"] * c if ms else np.nan, static_sig=ms["sig_pix"] * c if ms else np.nan)
                    for k, (ox, oy) in enumerate(OFFS):
                        mc = measure(diff, g, x1 + ox, y1 + oy, x2 + ox, y2 + oy)
                        ok = mc is not None and mc["bad4"] <= 0.2 * mc["n4"]
                        row[f"c2_{k}"] = mc["f2"] * c if ok else np.nan
                        row[f"c4_{k}"] = mc["f4"] * c if ok else np.nan
                        row[f"cs_{k}"] = mc["sig_pix"] * c if ok else np.nan
                    rows.append(row)
                    key = (oid, on["iexp"])
                    ix, iy = int(round(xc)), int(round(yc))
                    if key not in cuts and H < ix < 4088 - H and H < iy < 4088 - H:
                        sl = (slice(iy - H, iy + H + 1), slice(ix - H, ix + H + 1))
                        cuts[key] = np.stack([on["tot"][sl], ref["tot"][sl], diff[sl]]).astype(np.float32)
        print(f"[{gi + 1}/{len(files)}] det {det} {filt}: {len(ims)} images, rows so far {len(rows)}", flush=True)
        del ims
    pd.DataFrame(rows).to_csv(pre + "_pairs.csv", index=False)
    pd.DataFrame(stars).to_csv(pre + "_stars.csv", index=False)
    np.savez_compressed(pre + "_cuts.npz", keys=np.array([f"{o}|{i}" for o, i in cuts]), cuts=np.stack(list(cuts.values())))
    print("pairs", len(rows), "cutouts", len(cuts))


if __name__ == "__main__":
    main()

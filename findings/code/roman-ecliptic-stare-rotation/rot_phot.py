"""Rotation pipeline, pass B: astrometric refit, null-trail injection and forced photometry
(docs/04_prereg_rotation.md sections 3.1, 3.3, 3.4 and 5.1), from the boxes written by rot_cutouts.py.

Per object:
1. Refit of the track (section 3.1): trailed-PSF centroids on the difference boxes, searched within
   min(4, max(2, 3 sigma_old)) px of the old fit, accepted at S/N >= 5; polynomial fit (degree 1 or 2 by BIC,
   Huber loss) in the gnomonic frame; one repeat with radius min(4, max(1, 3 sigma_new)). Apertures are always
   placed on this fit, never recentred per epoch.
2. Forced photometry: capsules r = 2 and 4 px, background from the 8-14 px annulus, total flux = capsule sum /
   (trail-model fraction inside the good capsule pixels); per-epoch error from the empty-sky controls (scaled
   per segment) plus the object's Poisson term (gain x time from var_poisson).
3. Usable-epoch rules of section 3.4, recorded one flag per rule.
4. Null trails (section 5.1): constant trails at the object's segment flux, injected (with Poisson noise)
   along the refit track shifted to each stored parallel offset, seeded with the old track plus the same offset,
   and run through steps 1-3. The first 30 offsets (nearest first) whose usable-epoch count reaches 80% of the
   object's are kept.
5. Optional (--inject-var FILE): variable trails for completeness (section 5.2), injected the same way with
   parameters from FILE.

Usage: python -I rot_phot.py <k work dir> <boxes dir> <out dir> <oid,...|all> [--inject-var params.csv]
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.optimize import least_squares

PIX = 0.11
EXPT_H = 294.10974 / 3600
R_IN, R_OUT = 8.0, 14.0
N_NULL = 30
RNG = np.random.default_rng(20261211)


def design(x, y, x0, y0, s=300.0):
    u, v = (np.atleast_1d(x) - x0) / s, (np.atleast_1d(y) - y0) / s
    return np.vstack([u ** i * v ** j for i in range(4) for j in range(4 - i)]).T


def capdist(shape, x1, y1, x2, y2):
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    dx, dy = x2 - x1, y2 - y1
    L2 = dx * dx + dy * dy
    t = np.clip(((xx - x1) * dx + (yy - y1) * dy) / L2, 0, 1) if L2 > 0 else 0.0
    return np.hypot(xx - (x1 + t * dx), yy - (y1 + t * dy))


class PSF:
    """Empirical PSF with a cache of sub-pixel shifted copies (0.1 px grid)."""

    def __init__(self, P):
        self.P, self.h = P, P.shape[0] // 2
        self.cache = {}

    def at(self, fx, fy):
        k = (int(round(fx * 10)), int(round(fy * 10)))
        if k not in self.cache:
            self.cache[k] = ndimage.shift(self.P, (k[1] / 10, k[0] / 10), order=3, mode="constant")
        return self.cache[k]

    def trail(self, shape, x1, y1, x2, y2):
        """Trail of unit total flux. Light along the trail is weighted 6 s (1 - s) (s = fraction of the exposure):
        a straight-line fit to the up-the-ramp reads responds to light arriving at time tau in proportion to
        tau (T - tau). Measured on the development set: weight = parabolic fraction 1.01 (0.99-1.04)."""
        L = np.hypot(x2 - x1, y2 - y1)
        n = max(16, int(np.ceil(L * 3)) + 1)
        out = np.zeros(shape)
        h = self.h
        ss = (np.arange(n) + 0.5) / n
        ww = 6 * ss * (1 - ss)
        ww = ww / ww.sum()
        for s, wgt in zip(ss, ww):
            x, y = x1 + s * (x2 - x1), y1 + s * (y2 - y1)
            ix, iy = int(round(x)), int(round(y))
            st = self.at(x - ix, y - iy)
            ya, yb, xa, xb = iy - h, iy + h + 1, ix - h, ix + h + 1
            sya, sxa = max(0, -ya), max(0, -xa)
            ya, xa = max(ya, 0), max(xa, 0)
            yb, xb = min(yb, shape[0]), min(xb, shape[1])
            if yb > ya and xb > xa:
                out[ya:yb, xa:xb] += wgt * st[sya:sya + yb - ya, sxa:sxa + xb - xa]
        return out


class Seg:
    """One (detector, block) segment of one object: boxes + frame mappings."""

    def __init__(self, f, frames, psf):
        z = np.load(f)
        self.det, self.block = int(f.stem.split("_d")[1][:2]), int(f.stem.split("_b")[1])
        for k in z.files:
            setattr(self, k, z[k])
        self.fr = frames.set_index("iexp").loc[self.iexp]
        self.psf = psf
        for c in ("cpx", "cpy", "cgx", "cgy"):
            setattr(self, c, np.array([json.loads(v) for v in self.fr[c]]))

    def to_pix(self, i, gx, gy):
        r = self.fr.iloc[i]
        D = design(gx, gy, r.x0, r.y0)
        return D @ self.cpx[i], D @ self.cpy[i]

    def to_gnom(self, i, px, py):
        r = self.fr.iloc[i]
        D = design(px, py, r.px0, r.py0, s=1000.0)
        return D @ self.cgx[i], D @ self.cgy[i]


def robust_std(v):
    v = np.asarray(v)[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) > 2 else np.nan


def centroid(D, G, psf, x1, y1, x2, y2, R):
    """Trailed-PSF fit of (dx, dy, a, b) within radius R px of the prediction; returns dict or None."""
    shape = D.shape
    dd = capdist(shape, x1, y1, x2, y2)
    noise_px = robust_std(D[G & (dd > 6)])
    if not np.isfinite(noise_px) or noise_px <= 0:
        return None
    Dz = np.where(G, D, 0.0)
    M0 = psf.trail(shape, x1, y1, x2, y2)          # rendered once; shifted continuously below

    def model(dx, dy):
        return ndimage.shift(M0, (dy, dx), order=3, mode="constant")

    best = None
    for dy in range(-int(R), int(R) + 1):
        for dx in range(-int(R), int(R) + 1):
            if dx * dx + dy * dy > R * R:
                continue
            M = model(dx, dy)
            w = M * G
            s = (Dz * w).sum() / max((w * M).sum(), 1e-12)
            if best is None or s > best[0]:
                best = (s, dx, dy)
    if best is None or best[0] <= 0:
        return None
    sel = G & (dd <= R + 6)

    def resid(p):
        return ((p[2] * model(p[0], p[1]) + p[3] - D) / noise_px)[sel]

    try:
        r = least_squares(resid, [best[1], best[2], best[0], 0.0], x_scale=[0.1, 0.1, max(best[0], 1e-3), 0.1],
                          bounds=([-R - 0.5, -R - 0.5, -np.inf, -np.inf], [R + 0.5, R + 0.5, np.inf, np.inf]))
    except ValueError:
        return None
    J = r.jac
    try:
        cov = np.linalg.inv(J.T @ J) * max(1.0, 2 * r.cost / max(1, sel.sum() - 4))
    except np.linalg.LinAlgError:
        return None
    dx, dy, a = r.x[:3]
    if dx * dx + dy * dy > R * R or not np.all(np.isfinite(cov)):
        return None
    snr = a / np.sqrt(cov[2, 2])
    sx, sy = np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])
    # fix 2026-12-11 (post-freeze crash, prereg section 11): a singular fit can give a negative variance; such a centroid
    # used to reach fit_track with NaN errors and crash it, so rejecting it changes no run that completed
    if not (np.isfinite(snr) and np.isfinite(sx) and np.isfinite(sy)):
        return None
    return {"dx": dx, "dy": dy, "a": a, "snr": snr, "sx": sx, "sy": sy}


def fit_track(t, gx, gy, sx, sy, tm):
    """Polynomial (deg 1 or 2 by BIC, Huber) to gnomonic positions; returns (deg, coefs x, coefs y, covs)."""
    best = None
    for deg in (1, 2):
        if len(t) < deg + 3:
            continue
        V = np.vander(t - tm, deg + 1)
        res = []
        for g, s in ((gx, sx), (gy, sy)):
            p0 = np.polyfit(t - tm, g, deg)
            r = least_squares(lambda p: (V @ p - g) / s, p0, loss="huber", f_scale=1.5)
            W = V / s[:, None]
            chi2n = np.sum(((V @ r.x - g) / s) ** 2) / max(1, len(t) - deg - 1)
            cov = np.linalg.inv(W.T @ W) * max(1.0, chi2n)
            res.append((r.x, cov, np.sum(((V @ r.x - g) / s) ** 2)))
        bic = res[0][2] + res[1][2] + 2 * (deg + 1) * np.log(len(t))
        if best is None or bic < best[0]:
            best = (bic, deg, res)
    if best is None:
        return None
    _, deg, res = best
    return {"deg": deg, "tm": tm, "cx": res[0][0], "cy": res[1][0], "Cx": res[0][1], "Cy": res[1][1]}


def track_eval(tr, t):
    A = np.vander(np.atleast_1d(t) - tr["tm"], tr["deg"] + 1)
    gx, gy = A @ tr["cx"], A @ tr["cy"]
    sx = np.sqrt(np.einsum("ij,jk,ik->i", A, tr["Cx"], A))
    sy = np.sqrt(np.einsum("ij,jk,ik->i", A, tr["Cy"], A))
    return gx, gy, sx, sy


def old_track(o, m):
    tm = float(m.t_h.mean())
    deg = int(o.deg)
    V = np.vander(m.t_h.values - tm, deg + 1)
    C = np.linalg.inv(V.T @ V) * float(o.rms) ** 2
    return {"deg": deg, "tm": tm, "cx": np.polyfit(m.t_h - tm, m.x, deg), "cy": np.polyfit(m.t_h - tm, m.y, deg), "Cx": C, "Cy": C}


def shifted(tr, off_g):
    t2 = dict(tr)
    t2["cx"] = tr["cx"].copy()
    t2["cy"] = tr["cy"].copy()
    t2["cx"][-1] += off_g[0]
    t2["cy"][-1] += off_g[1]
    return t2


def endpoints(seg, i, tr):
    t = seg.t_h[i]
    gx, gy, sx, sy = track_eval(tr, [t - EXPT_H / 2, t + EXPT_H / 2, t])
    px, py = seg.to_pix(i, gx, gy)
    return px, py, max(sx[2], sy[2]) / PIX


def inject_boxes(segs, k, tr_true, flux_fn, gt_noise=True):
    """Return per-segment list of diff boxes with a trail injected (flux_fn(seg, i) in DN/s total)."""
    out = []
    for seg in segs:
        boxes = []
        for i in range(len(seg.iexp)):
            D = seg.diff[i, k].astype(float)
            if not np.isfinite(seg.bx[i, k]):
                boxes.append(None)
                continue
            px, py, _ = endpoints(seg, i, tr_true)
            bx, by = seg.bx[i, k], seg.by[i, k]
            M = seg.psf.trail(D.shape, px[0] - bx, py[0] - by, px[1] - bx, py[1] - by)
            F = flux_fn(seg, i)
            add = F * M
            if gt_noise:
                add = add + RNG.normal(0.0, 1.0, D.shape) * np.sqrt(np.clip(add, 0, None) / seg.fr["gt"].iloc[i])
            boxes.append(D + add)
        out.append(boxes)
    return out


def refit(segs, k, seed, boxes=None):
    """Section 3.1 on trail k; boxes overrides the stored diff (injections). Returns (track, n_acc, centroids)."""
    tr = seed
    cents = []
    for it, (rmin, rmax) in enumerate(((2.0, 4.0), (1.0, 4.0))):
        cents = []
        for si, seg in enumerate(segs):
            for i in range(len(seg.iexp)):
                if not np.isfinite(seg.bx[i, k]):
                    continue
                D = boxes[si][i] if boxes is not None else seg.diff[i, k].astype(float)
                if D is None:
                    continue
                G = seg.good[i, k] & np.isfinite(D)
                px, py, sp = endpoints(seg, i, tr)
                bx, by = seg.bx[i, k], seg.by[i, k]
                R = min(rmax, max(rmin, 3 * sp))
                c = centroid(np.where(G, D, 0.0), G, seg.psf, px[0] - bx, py[0] - by, px[1] - bx, py[1] - by, R)
                if c is None or c["snr"] < 5:
                    continue
                xm, ym = (px[0] + px[1]) / 2 + c["dx"], (py[0] + py[1]) / 2 + c["dy"]
                gx, gy = seg.to_gnom(i, [xm], [ym])
                cents.append((seg.t_h[i], gx[0], gy[0], max(c["sx"], 0.02) * PIX, max(c["sy"], 0.02) * PIX))
        if len(cents) < 6:
            return seed, len(cents), cents, False
        C = np.array(cents)
        new = fit_track(C[:, 0], C[:, 1], C[:, 2], C[:, 3], C[:, 4], seed["tm"])
        if new is None:
            return seed, len(cents), cents, False
        tr = new
    return tr, len(cents), cents, True


def photometry(segs, k, tr, boxes=None, F_seg=None):
    """Forced photometry on trail k along track tr; returns DataFrame (one row per epoch)."""
    rows = []
    for si, seg in enumerate(segs):
        for i in range(len(seg.iexp)):
            if not np.isfinite(seg.bx[i, k]):
                continue
            D = boxes[si][i] if boxes is not None else seg.diff[i, k].astype(float)
            if D is None:
                continue
            G = seg.good[i, k] & np.isfinite(D)
            px, py, sp = endpoints(seg, i, tr)
            bx, by = int(seg.bx[i, k]), int(seg.by[i, k])
            x1, y1, x2, y2 = px[0] - bx, py[0] - by, px[1] - bx, py[1] - by
            d = capdist(D.shape, x1, y1, x2, y2)
            ann = (d >= R_IN) & (d <= R_OUT) & G
            M = seg.psf.trail(D.shape, x1, y1, x2, y2)
            row = {"det": seg.det, "block": seg.block, "iexp": int(seg.iexp[i]), "t_h": float(seg.t_h[i]),
                   "sigpred_px": float(sp), "xmid": float((px[0] + px[1]) / 2), "ymid": float((py[0] + py[1]) / 2),
                   "trail_px": float(np.hypot(x2 - x1, y2 - y1)), "nref": int(seg.nref[i]),
                   "conv": float(seg.fr["conv"].iloc[i]), "gain_t": float(seg.fr["gt"].iloc[i]), "sky": float(seg.fr["sky"].iloc[i])}
            inbox = (min(x1, x2) - R_OUT >= 0) and (min(y1, y2) - R_OUT >= 0) and \
                    (max(x1, x2) + R_OUT < D.shape[1]) and (max(y1, y2) + R_OUT < D.shape[0])
            row["r_edge"] = bool(inbox and min(px.min(), py.min()) - R_OUT >= 4 and max(px.max(), py.max()) + R_OUT <= 4083)
            if not inbox or ann.sum() < 30:
                row.update({"ok_geom": False})
                rows.append(row)
                continue
            bg = float(np.median(D[ann]))
            sig_pix = robust_std(D[ann])
            row.update({"ok_geom": True, "bg": bg, "sig_pix": sig_pix})
            for r in (2, 4):
                ap = d <= r
                w = (M * (ap & G)).sum()
                row[f"s{r}"] = float((D[ap & G] - bg).sum())
                row[f"n{r}"] = int(ap.sum())
                row[f"bad{r}"] = int((ap & ~G).sum())
                row[f"w{r}"] = float(w)
                row[f"F{r}"] = row[f"s{r}"] / w if w > 0 else np.nan
                row[f"ctrl{r}"] = seg.ctrl[i, k, :, r // 2 - 1].tolist()
            # static-source residual (reference capsule) and reference saturation
            ref = seg.ref[i, k].astype(float)
            rg = np.isfinite(ref)
            rann = (d >= R_IN) & (d <= R_OUT) & rg
            row["ref_s2"] = float((ref[(d <= 2) & rg] - np.median(ref[rann])).sum()) if rann.sum() > 30 else np.nan
            row["ref_sat4"] = bool(seg.refsat[i, k][d <= 4].any())
            row["Mpeak"] = float(M.max())
            # cosmic-ray test (deviation 2026-12-11, logged): fit this epoch's own flux scale a (absorbs real
            # variability) and flag capsule pixels more than 6 sigma above a * model, with sigma^2 = sky^2 +
            # object Poisson + (0.05 a M_peak)^2. The model term is 5% of the trail's PEAK: on the development set
            # the PSF model misses the core by 7-16% of the peak (90th percentile), so the threshold (~0.3 x peak)
            # clears model mismatch; a per-pixel term or a 3x3 high-pass both rejected half of the long trails.
            cap = (d <= 4) & G
            a = float(((D - bg)[cap] * M[cap]).sum() / max((M[cap] ** 2).sum(), 1e-12))
            sp = np.sqrt(sig_pix ** 2 + abs(a) * M / row["gain_t"] + (0.05 * a * M.max()) ** 2)
            hit = cap & ((D - bg - a * M) > 6 * sp)
            row["n_spike_pix"] = int(hit.sum())
            rows.append(row)
    P = pd.DataFrame(rows)
    if P.empty or "s2" not in P:
        return P
    P["seg"] = P.det.astype(str) + ":" + P.block.astype(str)
    # per-segment error scale from the empty-sky controls (r = 2, 4)
    for r in (2, 4):
        e = np.full(len(P), np.nan)
        for sg, idx in P.groupby("seg").groups.items():
            sub = P.loc[idx]
            ratio = [np.array(c, float) / (s * np.sqrt(n)) for c, s, n in zip(sub[f"ctrl{r}"], sub.sig_pix, sub[f"n{r}"])
                     if np.isfinite(s) and s > 0]
            kscale = robust_std(np.concatenate(ratio)) if ratio else np.nan
            e[P.index.get_indexer(idx)] = kscale * sub.sig_pix * np.sqrt(sub[f"n{r}"])
        P[f"ebg{r}"] = e
        P[f"e{r}"] = np.sqrt(e ** 2 + np.clip(P[f"s{r}"], 0, None) / P.gain_t) / P[f"w{r}"]
    # segment flux (median total flux, r = 2) and the usable-epoch rules
    P["Fseg"] = P.groupby("seg").F2.transform("median")
    P["r_spike"] = P.n_spike_pix.fillna(0) == 0
    P["r_bad"] = P.bad2 <= 2
    P["r_sig"] = P.sigpred_px < 0.3
    P["r_static"] = (P.ref_s2 < 5 * P.Fseg * P.w2) & ~P.ref_sat4.fillna(True).astype(bool)
    P["usable0"] = P.ok_geom & P.r_edge & P.r_bad & P.r_sig & P.r_static & P.r_spike
    P["seg_n_usable"] = P.groupby("seg").usable0.transform("sum")
    P["usable"] = P.usable0 & (P.seg_n_usable >= 6)
    return P.drop(columns=["ctrl2", "ctrl4"])


def load_segs(bdir, oid):
    segs = []
    for f in sorted(bdir.glob(f"box_{oid}_*.npz")):
        det, block = f.stem.split("_d")[1][:2], f.stem.split("_b")[1]
        frames = pd.read_csv(bdir / f"frames_d{det}_b{block}.csv")
        segs.append(Seg(f, frames, PSF(np.load(bdir / f"psf_d{det}_b{block}.npy"))))
    return segs


def lightcurve_factor(row, t_h):
    """Relative flux of an injected (up to four-harmonic) light curve at times t_h (h), normalised to peak-to-peak amp_mag."""
    co = [(getattr(row, f"a{k}", 0.0), getattr(row, f"b{k}", 0.0)) for k in (1, 2, 3, 4)]   # a3..b4 optional

    def shape(x):
        return sum(a * np.cos(k * x) + b * np.sin(k * x) for k, (a, b) in enumerate(co, start=1))
    g = shape(2 * np.pi * (np.asarray(t_h) / row.P_h + row.phase))
    gg = shape(np.linspace(0, 1, 400) * 2 * np.pi)
    # choose scale c so that 2.5 log10((1 + c max) / (1 + c min)) = amp_mag
    r = 10 ** (0.4 * row.amp_mag)
    c = (r - 1) / (gg.max() - r * gg.min())
    return 1 + c * g


def run_injections(kdir, bdir, out, params):
    """Section 5.2: variable trails along host tracks shifted to stored null offsets."""
    O = pd.read_parquet(kdir / "real_objects.parquet").set_index("oid")
    Mem = pd.read_parquet(kdir / "real_object_members.parquet")
    Q = pd.read_csv(params)
    ss = (np.arange(16) + 0.5) / 16
    ww = 6 * ss * (1 - ss)
    ww /= ww.sum()
    for host, rows in Q.groupby("host"):
        segs = load_segs(bdir, host)
        hj = json.load(open(out / f"track_{host}.json"))["track"]
        z = np.zeros((hj["deg"] + 1, hj["deg"] + 1))      # the injected truth track has no uncertainty
        tr = {"deg": hj["deg"], "tm": hj["tm"], "cx": np.array(hj["cx"]), "cy": np.array(hj["cy"]), "Cx": z, "Cy": z}
        seed = old_track(O.loc[host], Mem[Mem.oid == host])
        vx, vy = np.polyval(np.polyder(seed["cx"]), 0.0), np.polyval(np.polyder(seed["cy"]), 0.0)
        nrm = np.array([-vy, vx]) / np.hypot(vx, vy)
        offs = segs[0].null_offsets_px
        res = []
        for row in rows.itertuples():
            k = int(row.trail_id)
            og = nrm * offs[k] * PIX
            truth = shifted(tr, og)
            F0 = 10 ** (-0.4 * (row.mag_ab - 31.4))     # nJy

            def flux(seg, i, row=row, F0=F0):
                t = seg.t_h[i] + (ss - 0.5) * EXPT_H
                return F0 / seg.fr["conv"].iloc[i] * float(np.sum(ww * lightcurve_factor(row, t)))

            boxes = inject_boxes(segs, k, truth, flux)
            trk, nacc, _, okk = refit(segs, k, shifted(seed, og), boxes)
            Pk = photometry(segs, k, trk, boxes)
            if Pk.empty:
                continue
            Pk["kind"], Pk["inj_id"], Pk["trail_id"], Pk["offset_px"] = "inject", int(row.inj_id), k, int(offs[k])
            Pk["refit_ok"] = okk
            res.append(Pk)
        if res:
            A = pd.concat(res, ignore_index=True)
            A.insert(0, "oid", host)
            A.to_parquet(out / f"inj_{host}.parquet", index=False)
            print(json.dumps({"host": host, "n_injected": int(A.inj_id.nunique())}), flush=True)


def main():
    kdir, bdir, out, which = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
    out.mkdir(parents=True, exist_ok=True)
    if "--inject-var" in sys.argv:
        run_injections(kdir, bdir, out, sys.argv[sys.argv.index("--inject-var") + 1])
        return
    O = pd.read_parquet(kdir / "real_objects.parquet").set_index("oid")
    Mem = pd.read_parquet(kdir / "real_object_members.parquet")
    files = sorted(bdir.glob("box_*.npz"))
    oids = sorted({f.stem.split("_")[1] for f in files}) if which == "all" else which.split(",")
    for oid in oids:
        segs = load_segs(bdir, oid)
        if not segs:
            continue
        o, m = O.loc[oid], Mem[Mem.oid == oid]
        seed = old_track(o, m)
        tr, nacc, _, ok = refit(segs, 0, seed)
        P0 = photometry(segs, 0, tr)
        P0["trail_id"], P0["offset_px"], P0["kind"] = 0, 0, "object"
        res = {"oid": oid, "refit_ok": ok, "n_centroids": nacc, "deg": tr["deg"], "n_epochs": int(len(P0)),
               "n_usable": int(P0.usable.sum()) if "usable" in P0 else 0}
        print(json.dumps(res), flush=True)
        allP = [P0]
        # null trails: constant flux = object's segment flux, along refit track + offset
        Fseg = P0.groupby("seg").F2.median().to_dict() if "F2" in P0 else {}
        vx, vy = np.polyval(np.polyder(seed["cx"]), 0.0), np.polyval(np.polyder(seed["cy"]), 0.0)
        nrm = np.array([-vy, vx]) / np.hypot(vx, vy)
        offs = segs[0].null_offsets_px
        kept = 0
        for k in range(1, len(offs)):
            if kept >= N_NULL or res["n_usable"] == 0:
                break
            og = nrm * offs[k] * PIX
            truth = shifted(tr, og)
            boxes = inject_boxes(segs, k, truth, lambda seg, i: Fseg.get(f"{seg.det}:{seg.block}", np.nan))
            trk, nacc_k, _, okk = refit(segs, k, shifted(seed, og), boxes)
            Pk = photometry(segs, k, trk, boxes)
            if Pk.empty or "usable" not in Pk or Pk.usable.sum() < 0.8 * res["n_usable"]:
                continue
            Pk["trail_id"], Pk["offset_px"], Pk["kind"] = k, int(offs[k]), "null"
            Pk["F_injected"] = Pk.seg.map(Fseg)
            Pk["refit_ok"] = okk
            allP.append(Pk)
            kept += 1
        res["n_null_kept"] = kept
        A = pd.concat(allP, ignore_index=True)
        A.insert(0, "oid", oid)
        A.to_parquet(out / f"phot_{oid}.parquet", index=False)
        res["track"] = {"deg": tr["deg"], "tm": tr["tm"], "cx": list(map(float, tr["cx"])), "cy": list(map(float, tr["cy"]))}
        json.dump(res, open(out / f"track_{oid}.json", "w"), indent=1)
        print(json.dumps({k: v for k, v in res.items() if k != "track"}), flush=True)


if __name__ == "__main__":
    main()

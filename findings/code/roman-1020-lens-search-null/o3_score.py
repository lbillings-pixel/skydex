"""Pixel lens score on cell stamps, with a simulated-lens injection control.

Usage: python -I o3_score.py <cells_dir> <targets.csv> <out_prefix> [n_inject_per_cell] [donor_dir1,donor_dir2]
(PSF borrowing for star-poor cells: see the comment above the main loop; writes <out_prefix>_psf_borrow.csv.)
For each target: PSF-match F087 to F158 (Gaussian, widths from the cell's stars), scale F158 to F087 in an annulus
0.2-0.6 arcsec, and take the blue-excess residual R = F087' - a F158. Segments of the smoothed R/noise above 2.5 at
0.45-3.0 arcsec from the centre are tested for arc shape (tangential, elongated or wide in angle).
score = S/N of the best arc + 0.5 x S/N of the best other feature at a similar radius on the far side (counter-image).
Injection: copies of random targets get an SIS-lensed exponential source (Einstein radius 0.5-2.0", source
r_e 0.08-0.25", offset 0.05-0.5 theta_E, lensed F158 22-25.5 AB, F087 - F158 = -0.3..0.3), convolved with the
cell's star PSF. Writes <out_prefix>_real.csv, _inj.csv and _inj_stamps.npz (for blind viewing).
"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy import ndimage as ndi
cdir, tpath, pre = sys.argv[1], sys.argv[2], sys.argv[3]
NINJ = int(sys.argv[4]) if len(sys.argv) > 4 else 4
PIX, HT = 0.056, 60
T = pd.read_csv(tpath).set_index("k")
rng = np.random.default_rng(20261210)
yy, xx = np.mgrid[-HT:HT + 1, -HT:HT + 1].astype(float); RR = np.hypot(xx, yy) * PIX; TH = np.arctan2(yy, xx)
border = RR > 3.0
def fill(x):
    m = ~np.isfinite(x)
    if not m.any(): return x
    w = (~m).astype(float); x0 = np.where(m, 0.0, x)
    sm = ndi.gaussian_filter(x0, 2.0) / np.maximum(ndi.gaussian_filter(w, 2.0), 1e-6)
    return np.where(m, np.nan_to_num(sm, nan=float(np.nanmedian(x))), x)
def psf_of(stars):
    stars = stars[np.isfinite(stars).all(axis=(1, 2))] if len(stars) else stars
    if len(stars) < 3: return None
    s = stars - np.median(stars[:, [0, -1], :], axis=(1, 2))[:, None, None]
    tot = s[:, 15:26, 15:26].sum(axis=(1, 2)); s = s[tot > 0] / tot[tot > 0, None, None]
    if len(s) < 3: return None
    p = np.median(s, axis=0); p = np.clip(p - np.median(p[[0, -1], :]), 0, None); return p / p.sum()
def sigma_of(p):
    if p is None: return None
    y, x = np.mgrid[:p.shape[0], :p.shape[1]]; c = p.shape[0] // 2; w = p * (np.hypot(x - c, y - c) < 6)
    return float(np.sqrt(((w * ((x - c) ** 2 + (y - c) ** 2)).sum() / w.sum()) / 2))
def star_mask(tx, ty, pts):
    """Pixels near point sources (catalogue is_extended False, F158 < 23.5) in a stamp centred on (tx, ty); radius grows with brightness."""
    m = np.zeros_like(RR, dtype=bool)
    if pts is None or len(pts) == 0: return m
    for x, y, mag in pts:
        dx, dy = x - tx, y - ty
        if abs(dx) > HT + 40 or abs(dy) > HT + 40: continue
        rad = 5 + max(0.0, 22.5 - mag) * (9 if mag < 19 else 5)
        m |= np.hypot(xx - dx, yy - dy) < rad
    return m
ANN_S = (RR > 0.5) & (RR < 1.8); PHI = TH[ANN_S]
def veto(a_raw, b_raw):
    """Reason to drop a target: saturated or masked core, detector edge in the stamp, or star-like spikes (6/12-fold symmetry)."""
    if (~np.isfinite(b_raw[RR < 0.3])).mean() > 0.02: return "masked core"
    if (~np.isfinite(b_raw)).mean() > 0.02 or (~np.isfinite(a_raw)).mean() > 0.02: return "edge"
    b = fill(b_raw); b = b - np.median(b[border]); v = b[ANN_S]
    f0 = abs(v.sum()) + 1e-12; f6 = abs((v * np.exp(6j * PHI)).sum()); f12 = abs((v * np.exp(12j * PHI)).sum())
    if (f6 + f12) / f0 > 0.12: return "spikes"
    return ""
def gaia_stars(cell):
    """Gaia DR3 stars in a cell as (x, y, G) on the cell grid, plus the star flag rule. Pixel positions from a quadratic fit
    of catalogue (ra, dec) -> (x, y). Star: parallax or proper motion above 3 sigma, or G < 19.5 with excess noise < 1 mas."""
    gp = f"o3/gaia/{cell}.csv"
    if not os.path.exists(gp): return None
    G = pd.read_csv(gp)
    if len(G) == 0: return np.zeros((0, 3))
    c = pd.read_parquet(f"o3/cat/{cell}_f158.parquet", columns=["x_centroid", "y_centroid", "ra_centroid", "dec_centroid"]).dropna().head(3000)
    r0, d0 = c.ra_centroid.mean(), c.dec_centroid.mean()
    def basis(ra, dec):
        u = (ra - r0) * np.cos(np.radians(d0)) * 3600; v = (dec - d0) * 3600
        return np.c_[np.ones_like(u), u, v, u * u, u * v, v * v]
    M = basis(c.ra_centroid.values, c.dec_centroid.values)
    cx = np.linalg.lstsq(M, c.x_centroid.values, rcond=None)[0]; cy = np.linalg.lstsq(M, c.y_centroid.values, rcond=None)[0]
    pm = np.hypot(G.pmra / G.pmra_error, G.pmdec / G.pmdec_error)
    star = (G.parallax_over_error > 3) | (pm > 3) | ((G.phot_g_mean_mag < 19.5) & (G.astrometric_excess_noise < 1.0))
    B = basis(G.ra.values, G.dec.values)
    return np.c_[B @ cx, B @ cy, G.phot_g_mean_mag.values][star.values]
def gaia_mask(tx, ty, gs):
    m = np.zeros_like(RR, dtype=bool); hit = False
    if gs is None: return m, hit
    for x, y, gm in gs:
        dx, dy = x - tx, y - ty
        if np.hypot(dx, dy) < 0.4 / PIX: hit = True; continue
        if abs(dx) > HT + 120 or abs(dy) > HT + 120: continue
        rad = 6 + max(0.0, 21 - gm) * (10 if gm < 17 else 6)
        m |= np.hypot(xx - dx, yy - dy) < rad
    return m, hit
def score(a, b, sa, sb, mask=None):
    a, b = fill(a), fill(b)
    a = a - np.median(a[border]); b = b - np.median(b[border])
    k = np.sqrt(max(sb ** 2 - sa ** 2, 0.04)); a2 = ndi.gaussian_filter(a, k)
    ann = (RR > 0.2) & (RR < 0.6) & (b > 0)
    al = float(np.median(a2[ann] / b[ann])) if ann.sum() > 20 else 0.0
    R = a2 - al * b; R0 = R.copy()
    # remove the azimuthally symmetric part (colour gradients, PSF mismatch); arcs are one-sided and survive
    rb = np.minimum((RR / PIX).astype(int), HT + 30); prof = ndi.median(R, labels=rb + 1, index=np.arange(1, rb.max() + 2))
    R = R - np.asarray(prof)[rb]; R[RR < 0.3] = 0.0
    if mask is not None: R[mask] = 0.0
    Rs = ndi.gaussian_filter(R, 1.2)
    sig = 1.4826 * np.median(np.abs(Rs[border] - np.median(Rs[border]))) + 1e-12; sig1 = 1.4826 * np.median(np.abs(R[border] - np.median(R[border]))) + 1e-12
    lab, n = ndi.label(Rs / sig > 2.5); feats = []
    for i in range(1, n + 1):
        m = lab == i; npx = int(m.sum())
        if npx < 12: continue
        w = np.clip(R[m], 0, None); 
        if w.sum() <= 0: continue
        cx, cy = (xx[m] * w).sum() / w.sum(), (yy[m] * w).sum() / w.sum(); r = np.hypot(cx, cy) * PIX
        if r < 0.45 or r > 3.0: continue
        sn = float(R[m].sum() / (sig1 * np.sqrt(npx)))
        dx, dy = xx[m] - cx, yy[m] - cy; cxx, cyy, cxy = (w * dx * dx).sum() / w.sum(), (w * dy * dy).sum() / w.sum(), (w * dx * dy).sum() / w.sum()
        l1, l2 = np.linalg.eigvalsh([[cxx, cxy], [cxy, cyy]])[::-1]; el = np.sqrt(l1 / max(l2, 1e-6))
        ang = 0.5 * np.arctan2(2 * cxy, cxx - cyy); tang = np.arctan2(cy, cx) + np.pi / 2
        dt = np.degrees(abs((ang - tang + np.pi / 2) % np.pi - np.pi / 2))
        th = np.unwrap(np.sort(TH[m])); span = np.degrees(np.ptp(np.angle(np.exp(1j * (TH[m] - np.arctan2(cy, cx))))))
        rr_ = np.hypot(xx[m], yy[m]); dphi = np.angle(np.exp(1j * (TH[m] - np.arctan2(cy, cx))))
        rad_ext = np.sqrt((w * (rr_ - (w * rr_).sum() / w.sum()) ** 2).sum() / w.sum()) + 0.5
        tan_ext = (r / PIX) * np.sqrt((w * dphi ** 2).sum() / w.sum())
        arc = ((dt < 30 and el > 1.6) or span > 40) and tan_ext / rad_ext >= 1.8
        feats.append(dict(r=r, sn=sn, el=el, dt=dt, span=span, arc=arc, phi=np.arctan2(cy, cx), lw=tan_ext / rad_ext, seg=i, npx=npx, smaj=np.sqrt(l1) * PIX, smin=np.sqrt(max(l2, 0)) * PIX))
    DEBUG["last"] = (R, Rs / sig); DEBUG["feats"] = feats; DEBUG["lab"] = (lab, R, sig1)
    # ring: a narrow positive bump in the radial profile of the unsubtracted residual (masked pixels left out)
    ok = (RR > 0.3) & ~(mask if mask is not None else np.zeros_like(RR, dtype=bool))
    rbin = (RR / PIX).astype(int); nb = int(3.2 / PIX)
    cnt_ = np.bincount(rbin[ok], minlength=nb + 1)[:nb + 1]; sm_ = np.bincount(rbin[ok], weights=R0[ok], minlength=nb + 1)[:nb + 1]
    prof = sm_ / np.maximum(cnt_, 1); err = sig1 / np.sqrt(np.maximum(cnt_, 1))
    base = ndi.median_filter(prof, size=15, mode="nearest"); zz = (prof - base) / err
    ring = 0.0
    for r0 in range(int(0.45 / PIX), nb - 3):
        if cnt_[r0] < 30: continue
        w = slice(r0 - 2, r0 + 3); frac_ok = cnt_[r0] / (2 * np.pi * max(r0, 1))
        if frac_ok < 0.6: continue
        ring = max(ring, float(zz[w].sum() / np.sqrt(5)))
    # pair: two features at similar radius on opposite sides (doubles, quads)
    pair = 0.0
    for i1 in range(len(feats)):
        for i2 in range(i1 + 1, len(feats)):
            f1, f2 = feats[i1], feats[i2]
            if abs(f1["r"] - f2["r"]) < 0.35 * max(f1["r"], f2["r"]) and abs(np.angle(np.exp(1j * (f1["phi"] - f2["phi"])))) > 2 * np.pi / 3:
                pair = max(pair, min(f1["sn"], f2["sn"]))
    arcs = [f for f in feats if f["arc"]]; arc = 0.0; rb_ = np.nan
    if arcs:
        best = max(arcs, key=lambda f: f["sn"]); cnt = 0.0; rb_ = best["r"]
        for f in feats:
            if f is best: continue
            if abs(f["r"] - best["r"]) < 0.4 * best["r"] + 0.2 and abs(np.angle(np.exp(1j * (f["phi"] - best["phi"])))) > np.pi / 2: cnt = max(cnt, f["sn"])
        arc = best["sn"] + 0.5 * cnt
    DEBUG["parts"] = (arc, ring, pair)
    return max(arc, 2.0 * ring, 1.5 * pair), al, len(feats), len(arcs), rb_
def sis_image(theta_e, beta, re, q, pa, ss=3):
    g = (np.arange(-HT * ss, HT * ss + ss) + 0.5) / ss - 0.5
    X, Y = np.meshgrid(g * PIX, g * PIX); r = np.hypot(X, Y) + 1e-9
    bx, by = X - theta_e * X / r - beta[0], Y - theta_e * Y / r - beta[1]
    c, s = np.cos(pa), np.sin(pa); u, v = c * bx + s * by, (-s * bx + c * by) / q
    I = np.exp(-1.678 * np.hypot(u, v) / re)
    n = 2 * HT + 1; return I[:n * ss, :n * ss].reshape(n, ss, n, ss).mean(axis=(1, 3))
def conv(img, p):
    if p is None: return ndi.gaussian_filter(img, 1.2)
    return np.clip(np.real(np.fft.ifft2(np.fft.fft2(img) * np.fft.fft2(np.pad(p, [(0, img.shape[0] - p.shape[0]), (0, img.shape[1] - p.shape[1])]), axes=(0, 1)))), None, None)
def conv_c(img, p):
    out = conv(img, p); c = p.shape[0] // 2 if p is not None else 0
    return np.roll(out, (-c, -c), axis=(0, 1)) if p is not None else out
DEBUG = {}
real, inj, istamps, vetoed = [], [], {}, []
files = sorted(f for f in glob.glob(os.path.join(cdir, "*.npz")) if not f.endswith(".part.npz"))
# PSF borrowing (added 2026-12-10, round 3): a cell whose own stars give no PSF in a band takes that band's PSF from the
# nearest cell (by grid x/y index) of the same field with its own PSF, searched in cdir plus the donor dirs given as
# argv[5] (comma separated). Before this, such cells used sigma 1.0 / 1.3 px and a 1.2 px Gaussian for injections.
ddirs = [cdir] + ([d for d in sys.argv[5].split(",") if d] if len(sys.argv) > 5 else [])
def cell_xy(c):
    fld, rest = c.split("x"); x, y = rest.split("y"); return fld, int(x), int(y)
own = {}
for d in ddirs:
    for g in sorted(glob.glob(os.path.join(d, "*.npz"))):
        if g.endswith(".part.npz"): continue
        c = os.path.basename(g)[:-4]
        if c in own: continue
        Zs = np.load(g, allow_pickle=True); ps = [psf_of(Zs["s_f087"]), psf_of(Zs["s_f158"])]
        # sanity bound: an own PSF with sigma outside 1.2-2.6 px counts as missing (round 3 cell 248p76x39y53 gave 3.0 / 0.05
        # against medians 1.69 / 1.97; no round-2 cell is outside the bound; o3/psf_loo.txt)
        own[c] = tuple(p if p is not None and 1.2 <= sigma_of(p) <= 2.6 else None for p in ps)
borrow = []
def psf_for(cell, band):
    p = own[cell][band]
    if p is not None: return p
    fld, x, y = cell_xy(cell); best = None
    for c, ps in own.items():
        if ps[band] is None or c == cell: continue
        f2, x2, y2 = cell_xy(c)
        if f2 != fld: continue
        dist = float(np.hypot(x2 - x, y2 - y))
        if best is None or (dist, c) < best[:2]: best = (dist, c)
    if best is None:
        # no same-field donor (round 3: 318m18x33y70, the only cell of its field, 1 star): pixel-wise median of all own PSFs
        p = np.median(np.stack([ps[band] for ps in own.values() if ps[band] is not None]), axis=0); p = p / p.sum()
        borrow.append((cell, ("f087", "f158")[band], "global_median", np.nan, sigma_of(p))); return p
    borrow.append((cell, ("f087", "f158")[band], best[1], best[0], sigma_of(own[best[1]][band]))); return own[best[1]][band]
for fi, f in enumerate(files):
    cell = os.path.basename(f)[:-4]; Z = np.load(f, allow_pickle=True); keys = np.array([str(x) for x in Z["k"]])
    if len(keys) == 0: continue
    pa_, pb_ = psf_for(cell, 0), psf_for(cell, 1)
    cat = pd.read_parquet(f"o3/cat/{cell}_f158.parquet", columns=["x_centroid", "y_centroid", "kron_abmag", "is_extended"]).dropna()
    pts = cat[(~cat.is_extended) & (cat.kron_abmag < 23.5)][["x_centroid", "y_centroid", "kron_abmag"]].values
    txy = T.loc[[k for k in keys]][["x", "y"]].values if all(k in T.index for k in keys) else None
    gs = gaia_stars(cell); masks, ghit = [], []
    for i in range(len(keys)):
        m1 = star_mask(txy[i][0], txy[i][1], pts) if txy is not None else np.zeros_like(RR, dtype=bool)
        m2, h = gaia_mask(txy[i][0], txy[i][1], gs) if txy is not None else (np.zeros_like(RR, dtype=bool), False)
        masks.append(m1 | m2); ghit.append(h); sa, sb = sigma_of(pa_) or 1.0, sigma_of(pb_) or 1.3
    A, B = np.stack([fill(x) for x in Z["t_f087"]]), np.stack([fill(x) for x in Z["t_f158"]])
    # data units -> nJy from the catalogue magnitudes of the targets (3" aperture vs Kron)
    tt = T.loc[[k for k in keys if k in T.index]]
    ap = (RR < 3.0); fb = np.array([(B[i] - np.median(B[i][border]))[ap].sum() for i in range(len(keys))])
    cal = np.nanmedian(10 ** (-0.4 * (tt.m158.values - 31.4)) / np.where(fb > 0, fb, np.nan)) if len(tt) == len(keys) else np.nan
    for i, k in enumerate(keys):
        vt = "gaia star" if ghit[i] else veto(Z["t_f087"][i], Z["t_f158"][i])
        if not vt and masks[i][RR < 1.0].mean() > 0.3: vt = "star nearby"
        vetoed.append(vt)
        s, al, nf, na, rb = score(A[i], B[i], sa, sb, masks[i]); real.append((cell, k, s, al, nf, na, rb, sa, sb, vt) + tuple(DEBUG.get("parts", (0, 0, 0))))
    if not np.isfinite(cal): continue
    okidx = [i for i in range(len(keys)) if vetoed[-len(keys) + i] == ""]
    if not okidx: continue
    for j in range(NINJ):
        i = int(okidx[rng.integers(len(okidx))]); te = rng.uniform(0.5, 2.0); bmag = te * rng.uniform(0.05, 0.5); ph = rng.uniform(0, 2 * np.pi)
        img = sis_image(te, (bmag * np.cos(ph), bmag * np.sin(ph)), rng.uniform(0.08, 0.25), rng.uniform(0.5, 1.0), rng.uniform(0, np.pi))
        m158 = rng.uniform(22.0, 25.5); col = rng.uniform(-0.3, 0.3)
        fl158 = 10 ** (-0.4 * (m158 - 31.4)) / cal; fl087 = 10 ** (-0.4 * (m158 + col - 31.4)) / cal
        ib = conv_c(img / img.sum() * fl158, pb_); ia = conv_c(img / img.sum() * fl087, pa_)
        a2, b2 = A[i] + ia, B[i] + ib
        s, al, nf, na, rb = score(a2, b2, sa, sb, masks[i])
        iid = f"{cell}_{j}"; inj.append((cell, keys[i], iid, te, bmag / te, m158, col, s, nf, na, rb) + tuple(DEBUG.get("parts", (0, 0, 0)))); istamps[iid] = np.stack([a2, b2]).astype(np.float32)
    if fi % 20 == 0: print(fi + 1, "/", len(files), cell, "psf sigma", round(sa, 2), round(sb, 2), "cal", f"{cal:.3g}", flush=True)
Rl = pd.DataFrame(real, columns=["cell", "k", "score", "alpha", "nfeat", "narc", "r_best", "sig087", "sig158", "veto", "arc", "ring", "pair"]); Rl.to_csv(pre + "_real.csv", index=False)
In = pd.DataFrame(inj, columns=["cell", "k", "iid", "theta_e", "beta_frac", "m158_arc", "col", "score", "nfeat", "narc", "r_best", "arc", "ring", "pair"]); In.to_csv(pre + "_inj.csv", index=False)
np.savez_compressed(pre + "_inj_stamps.npz", **istamps)
pd.DataFrame(borrow, columns=["cell", "band", "donor", "grid_dist", "donor_sigma"]).to_csv(pre + "_psf_borrow.csv", index=False)
print("PSF borrowed:", len(borrow), "cell-bands in", len({b[0] for b in borrow}), "cells; max grid distance", max((b[3] for b in borrow if np.isfinite(b[3])), default=0),
      "; global-median fallbacks", sum(b[2] == "global_median" for b in borrow))
print(len(Rl), "real targets;", Rl.veto.replace("", "kept").value_counts().to_dict(), ";", len(In), "injections"); Rl = Rl[Rl.veto.fillna("") == ""]
for q in (0.9, 0.95, 0.975, 0.99):
    th = Rl.score.quantile(q); print(f"threshold {th:.1f} (top {100 * (1 - q):.1f}% of real): recall {(In.score >= th).mean():.2f}")

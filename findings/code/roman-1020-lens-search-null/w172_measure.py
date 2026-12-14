"""w172 audit: feature masks, per-feature measurements, ridge, tests 1-3 of o3/w175_followup_rule.md.
Usage: python -I w172_measure.py <stamps.npz> <out_prefix>
Adapted from tools/o3_vet.py, w175_model.py, w175_ridge.py, w175_sed.py: bands by name, 0.055"/px, masks built on the
elliptical-model residual (three features; a 180-degree rotation residual would fold them onto each other).
Array frame: angle = atan2(y - c, x - c), y up in the panels. Sky PA = 90 - angle (E = +x, N = +y; orientation borrowed
from the neighbouring cell 248p76x42y47 in o3/orient_fields.txt, not measured for this cell).

THRESHOLDS WRITTEN BEFORE RUNNING (2026-12-14):
 primary arc = the feature whose radius matches the scorer's best arc (0.79"); other features are secondaries.
 test 1 DOWN: summed-residual ridge S/N > 3 in >= 27 of 36 azimuth bins (near-closed ring) at the features' radii,
              or gap (0.4" to inner edge - 0.1", along the primary arc's azimuths) mean S/N exceeds control by > 3 sigma.
        UP:   gap within 2 sigma of control AND ring coverage < 18 of 36 bins.   otherwise NOWHERE.
 test 2 as written in the rule (>= 5 sigma predicted and unseen -> DOWN; >= 3 sigma excess with the arc's colour -> UP).
 test 3 as written: arc vs outskirts at the same radius, per colour m_band - m_F158, PSF floor added in quadrature;
        DOWN all |diff| < 2 sigma; UP any colour differs by > 3 sigma; else NOWHERE.
"""
import sys, numpy as np
from scipy import ndimage as nd
from scipy.optimize import least_squares
from PIL import Image, ImageDraw
npz, pre = sys.argv[1:3]; THR = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
PIX = 0.055; UNIT = 1e6 * (PIX / 206265) ** 2 * 1e9
D = np.load(npz, allow_pickle=True); F = [str(f) for f in D["filters"]]; Z = np.nan_to_num(D["c0000"]).astype(float); NB = len(F)
n = Z.shape[0]; c = n // 2; yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * PIX; ang = np.degrees(np.arctan2(yy - c, xx - c))
B = {f: i for i, f in enumerate(F)}
s = nd.gaussian_filter(Z[..., B["f158"]], 2); py, px = np.unravel_index(np.argmax(np.where(rr < 0.5, s, -np.inf)), s.shape)
cube = np.dstack([nd.shift(Z[..., i], (c - py, c - px), order=1) for i in range(NB)])
cube -= np.array([np.median(cube[..., i][rr > 4.0]) for i in range(NB)])
mad = lambda a: 1.4826 * np.median(np.abs(a - np.median(a))); noise = np.array([mad(cube[..., i][rr > 4.0]) for i in range(NB)])
# sub-pixel centre: free-centre ellipse through the F184 isophotes at 0.5 and 0.25 of the peak (the F158 peak pixel is only good to 1 px,
# and a 0.3 px centring error leaves a strong dipole under a steep core)
def free_iso(img, frac):
    sm = nd.gaussian_filter(img, 1.0); lev = sm[c - 1:c + 2, c - 1:c + 2].max() * frac; P = []
    for a in np.arange(0, 360, 5):
        t = np.radians(a); rs = np.arange(0.05, 3.5, 0.01); v = nd.map_coordinates(sm, [c + rs / PIX * np.sin(t), c + rs / PIX * np.cos(t)], order=1); k = np.flatnonzero(v < lev)
        if len(k): P.append((rs[k[0]] * np.cos(t), rs[k[0]] * np.sin(t)))
    P = np.array(P)
    def fe(p):
        x0, y0, a_, q, th = p; u = (P[:, 0] - x0) * np.cos(th) + (P[:, 1] - y0) * np.sin(th); v_ = -(P[:, 0] - x0) * np.sin(th) + (P[:, 1] - y0) * np.cos(th); return np.hypot(u, v_ / q) - a_
    return min((least_squares(fe, [0, 0, np.hypot(*P.T).max(), 0.8, t0], bounds=([-1, -1, 0.02, 0.2, -np.pi], [1, 1, 5, 1, np.pi])) for t0 in (-1.2, -0.4, 0.4, 1.2)), key=lambda s_: s_.cost).x
cen = np.mean([free_iso(cube[..., B[f]], fr)[:2] for f in ("f158", "f184", "f213") for fr in (0.5, 0.25)], axis=0); xc, yc = c + cen[0] / PIX, c + cen[1] / PIX
print(f"sub-pixel centre from inner isophotes (F158, F184, F213 at 0.5 and 0.25 of peak): ({cen[0]:+.3f}, {cen[1]:+.3f})\" = ({cen[0] / PIX:+.2f}, {cen[1] / PIX:+.2f}) px from the F158 peak pixel")
rr = np.hypot(xx - xc, yy - yc) * PIX; ang = np.degrees(np.arctan2(yy - yc, xx - xc))
mag = lambda nJy: 31.4 - 2.5 * np.log10(nJy) if nJy > 0 else float("nan")
grow = lambda mk, k: nd.binary_dilation(mk, iterations=k)
print(f"pixel {PIX}\", {UNIT:.1f} nJy per data unit if MJy/sr. Calibration check: F158 sum r<3\" = {mag(cube[..., B['f158']][rr < 3].sum() * UNIT):.2f} AB (given catalogue F158 18.81)")
# ---- galaxy shape: moments of F184 at r<0.8" (inner) and isophote ellipse further out (features masked later)
def shape(img, m):
    w = np.clip(img[m], 0, None); dx, dy = xx[m] - xc, yy[m] - yc
    cxx, cyy, cxy = (w * dx * dx).sum() / w.sum(), (w * dy * dy).sum() / w.sum(), (w * dx * dy).sum() / w.sum()
    l1, l2 = np.linalg.eigvalsh([[cxx, cxy], [cxy, cyy]])[::-1]; return np.sqrt(l2 / l1), 0.5 * np.arctan2(2 * cxy, cxx - cyy)
def ell_r(q, pa):
    u = (xx - xc) * np.cos(pa) + (yy - yc) * np.sin(pa); v = -(xx - xc) * np.sin(pa) + (yy - yc) * np.cos(pa); return np.hypot(u, v / q) * PIX * np.sqrt(q)
def model(img, ex, re):
    rb = np.round(re / PIX).astype(int); ok = ~ex
    prof = np.array([np.median(img[(rb == b) & ok]) if ((rb == b) & ok).sum() > 5 else np.nan for b in range(rb.max() + 1)])
    good = np.isfinite(prof); prof = np.where(good, prof, np.interp(np.arange(len(prof)), np.flatnonzero(good), prof[good])); return prof[rb]
def isofit(img, ex, r_as):
    """ellipse through the isophote whose level is the median of img at circular radius r_as (masked pixels left out)."""
    sm = nd.gaussian_filter(img, 1.0); lev = np.median(sm[(np.abs(rr - r_as) < 0.03) & ~ex]); th, rad = [], []
    for a in np.arange(-180, 180, 6):
        t = np.radians(a + 3); rs = np.arange(0.2, 3.0, 0.01); xs, ys = xc + rs / PIX * np.cos(t), yc + rs / PIX * np.sin(t)
        v = nd.map_coordinates(sm, [ys, xs], order=1); e = nd.map_coordinates(ex.astype(float), [ys, xs], order=0) > 0.5
        k = np.flatnonzero(v < lev)
        if len(k) and not e[max(k[0] - 8, 0):k[0] + 8].any(): th.append(t); rad.append(rs[k[0]])
    th, rad = np.array(th), np.array(rad)
    if len(th) < 8: return r_as, 1.0, 0.0, len(th), float("nan")
    f = lambda p: p[0] * p[1] / np.sqrt((p[1] * np.cos(th - p[2])) ** 2 + np.sin(th - p[2]) ** 2) - rad
    p = min((least_squares(f, [rad.max(), 0.7, t0], bounds=([0.1, 0.2, -np.pi], [5, 1.0, np.pi])) for t0 in (-1.2, -0.4, 0.4, 1.2)), key=lambda s_: s_.cost).x
    return p[0], p[1], np.degrees(p[2]) % 180, len(th), np.std(f(p))
q0, pa0 = shape(cube[..., B["f184"]], rr < 0.8)
print(f"galaxy shape, F184 moments r<0.8\": q {q0:.2f}, PA {np.degrees(pa0) % 180:.0f} deg (array frame)")
# ---- pass 1 masks from the scorer's blue residual (azimuthal median removed); later passes from the model residual of F087+F106
def detect(R, thr=3.0, rin=0.4, rout=2.0, minpx=15):
    det = nd.gaussian_filter(R, 1.5); ns = mad(det[rr > 4.0]); lab, nl = nd.label((det > thr * ns) & (rr > rin) & (rr < rout))
    keep = [i for i in range(1, nl + 1) if (lab == i).sum() >= minpx]; return det, ns, lab, keep
b158 = cube[..., B["f158"]]; a2 = nd.gaussian_filter(cube[..., B["f087"]], 1.08); annm = (rr > 0.2) & (rr < 0.6); al = np.median(a2[annm] / b158[annm])
R1 = a2 - al * b158; rbi = (rr / PIX).astype(int); R1 = R1 - np.asarray(nd.median(R1, labels=rbi + 1, index=np.arange(1, rbi.max() + 2)))[rbi]
_, _, lab, keep = detect(R1); excl = grow(np.isin(lab, keep), 3); print("pass-1 mask (scorer residual):", int(np.isin(lab, keep).sum()), "px in", len(keep), "pieces")
far = grow((nd.gaussian_filter(b158 - model(b158, excl, ell_r(q0, pa0)), 1) > 2.5 * noise[B["f158"]]) & (rr > 2.2), 3)
RAD = (0.3, 0.5, 0.7, 0.9, 1.1, 1.4, 1.8, 2.3)
def ell_var(img, ex):
    """elliptical radius with q and PA varying with radius (isophote fits in a red band, features masked)."""
    fits = [isofit(img, ex, r_as) for r_as in RAD]; a_ = np.array([f_[0] for f_ in fits]); q_ = np.array([f_[1] for f_ in fits]); p2 = np.unwrap(2 * np.radians([f_[2] for f_ in fits])) / 2
    o = np.argsort(a_); a_, q_, p2 = a_[o], q_[o], p2[o]; ai = rr.copy()
    for _ in range(12):
        qi, pi_ = np.interp(ai, a_, q_), np.interp(ai, a_, p2); u = (xx - xc) * np.cos(pi_) + (yy - yc) * np.sin(pi_); v = -(xx - xc) * np.sin(pi_) + (yy - yc) * np.cos(pi_); ai = np.hypot(u, v / qi) * PIX
    return ai, fits
seed = np.isin(lab, keep)                      # pass-1 pieces, ungrown: used only to skip rays in the isophote fits
re, fits = ell_var(cube[..., B["f184"]], seed | far)
for it in range(2):                            # the exclusion mask is NOT allowed to run away: detection twice, same isophotes
    Rb = sum(cube[..., B[f]] - model(cube[..., B[f]], excl | far, re) for f in ("f087", "f106"))
    det, nsig, lab, keep = detect(Rb, thr=THR); excl = grow(np.isin(lab, keep), 3); print(f"pass {it + 2} mask (model residual, S/N > {THR}):", int(np.isin(lab, keep).sum()), "px in", len(keep), "pieces")
print("galaxy isophotes (F184, features masked), used for the model: semi-major a, q, PA (array frame), rays used, rms")
for r_as, f_ in zip(RAD, fits): print(f"   level at r={r_as}\": a {f_[0]:.2f}\", q {f_[1]:.2f}, PA {f_[2]:.0f} deg ({f_[3]} of 60 rays, rms {f_[4]:.3f}\")")
for r_as in (0.7, 0.9, 1.1):
    f_ = isofit(cube[..., B["f158"]], seed | far, r_as); print(f"   F158 check, level at r={r_as}\": a {f_[0]:.2f}\", q {f_[1]:.2f}, PA {f_[2]:.0f} deg ({f_[3]} rays)")
M = np.dstack([model(cube[..., i], excl | far, re) for i in range(NB)]); R = cube - M
k9 = RAD.index(0.9); q0, pa0 = fits[k9][1], np.radians(fits[k9][2])
# variant models (systematic): outer-isophote shape; features + mirrors masked
Rv1 = cube - np.dstack([model(cube[..., i], excl | far, ell_var(cube[..., B["f158"]], seed | far)[0]) for i in range(NB)])   # isophote shapes from F158
# (a variant with the features' mirrors masked as well was tried and dropped: it leaves 0% of the annulus pixels at 0.6-0.8" unmasked, so its profile is pure interpolation)
Rv3 = cube - np.dstack([model(cube[..., i], excl | far, ell_r(q0, pa0)) for i in range(NB)])          # one fixed shape (isophote at 0.9"), as w175_model.py does
# features, ordered by size
feats = sorted(keep, key=lambda i: -(lab == i).sum()); masks = {}
print(f"\nfeatures: S/N > {THR:g} pieces of smoothed (F087+F106) model residual, 0.4-2.0\", >= 15 px: {len(feats)}")
for j, i in enumerate(feats):
    m = lab == i; masks[f"f{j + 1}"] = m
allm = np.isin(lab, feats)
names = list(masks)
def circ_mean(a): return np.degrees(np.angle(np.exp(1j * np.radians(a)).mean()))
def rot_vals(img, mk, avoid):
    vals = []
    for a in range(20, 360, 20):
        m2 = nd.rotate(mk.astype(float), a, reshape=False, order=0) > 0.5
        if (m2 & avoid).any(): continue
        vals.append(img[m2].sum())
    return vals
gal = {f: M[..., B[f]][rr < 1.0].sum() * UNIT for f in F}
print("galaxy model r<1\" AB:", " ".join(f"{f} {mag(gal[f]):.2f}" for f in F))
col = lambda a, b: -2.5 * np.log10(a / b) if a > 0 and b > 0 else float("nan")
rows = []; SED = {}
for nm in names:
    m = masks[nm]; A = ang[m]; a_c = circ_mean(A); dA = (A - a_c + 180) % 360 - 180; R_ = rr[m]
    w = np.clip(det[m], 0, None); X = np.c_[xx[m] - xc, yy[m] - yc].astype(float); mu = np.average(X, axis=0, weights=w)
    ev, evec = np.linalg.eigh(np.cov((X - mu).T, aweights=w)); u = evec[:, 1]; v = np.array([-u[1], u[0]]); t = (X - mu) @ u; qv = (X - mu) @ v
    ar = np.sqrt(ev[1] / ev[0]); tang = np.degrees(abs(np.angle(np.exp(1j * (np.arctan2(u[1], u[0]) - np.arctan2(mu[1], mu[0]) - np.pi / 2)) ** 2) / 2))
    bins = np.linspace(t.min(), t.max(), 9); tc, qc = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s_ = (t >= lo) & (t <= hi)
        if w[s_].sum() > 0: tc.append(np.average(t[s_], weights=w[s_])); qc.append(np.average(qv[s_], weights=w[s_]))
    tc, qc = np.array(tc), np.array(qc); cf = np.polyfit(tc, qc, 2); Lr = tc.max() - tc.min(); sag = -cf[0] * (Lr / 2) ** 2
    toward = np.sign(-(mu @ v)) if (mu @ v) != 0 else 1; sag_l = sag * toward; err = np.std(qc - np.polyval(cf, tc)) / np.sqrt(len(tc)) * 2
    Rm = np.hypot(*mu) * PIX; expct = (Lr * PIX) ** 2 / (8 * Rm); half = min(Lr * PIX / 2 / Rm, 1.0); exact = Rm * (1 - np.sqrt(1 - half ** 2))
    if expct < 3 * err * PIX: verdict = "inconclusive (expected bow < 3 x error)"
    elif sag_l < 0 and abs(abs(sag) * PIX - expct) < 2 * err * PIX + 0.3 * expct: verdict = "consistent with an arc about the galaxy"
    elif abs(sag) * PIX < expct - 2 * err * PIX: verdict = "straighter than an arc about the galaxy"
    else: verdict = "curved, but not as an arc about the galaxy"
    # free-centre circle through the ridge points (Kasa fit), bootstrap over mask pixels
    pts = np.c_[mu[0] + np.outer(tc, u)[:, 0] + np.outer(qc, v)[:, 0], mu[1] + np.outer(tc, u)[:, 1] + np.outer(qc, v)[:, 1]]
    def kasa(P):
        A_ = np.c_[2 * P[:, 0], 2 * P[:, 1], np.ones(len(P))]; s_, *_ = np.linalg.lstsq(A_, (P ** 2).sum(axis=1), rcond=None); return s_[0], s_[1], np.sqrt(s_[2] + s_[0] ** 2 + s_[1] ** 2)
    cx_, cy_, cr_ = kasa(pts); rng = np.random.default_rng(1); bs = []
    for _ in range(200):
        k = rng.integers(0, len(X), len(X)); Xb, wb = X[k], w[k]; tb, qb = (Xb - mu) @ u, (Xb - mu) @ v; P = []
        for lo, hi in zip(bins[:-1], bins[1:]):
            s_ = (tb >= lo) & (tb <= hi)
            if wb[s_].sum() > 0: tt, qq_ = np.average(tb[s_], weights=wb[s_]), np.average(qb[s_], weights=wb[s_]); P.append(mu + tt * u + qq_ * v)
        if len(P) >= 4: bs.append(kasa(np.array(P)))
    bs = np.array(bs) * PIX
    print(f"\n{nm}: {m.sum()} px; radius mean {R_.mean():.2f}\" ({R_.min():.2f}-{R_.max():.2f}); array angle centre {a_c:.0f} deg, range {a_c + dA.min():.0f}..{a_c + dA.max():.0f} "
          f"({np.ptp(dA):.0f} deg); sky PA {(90 - (a_c + dA.max())) % 360:.0f}..{(90 - (a_c + dA.min())) % 360:.0f} deg (east of north, if E = +x and N = +y as in the neighbouring cell)")
    print(f"  shape: length {Lr * PIX:.2f}\", axis ratio {ar:.1f}, angle from tangential {tang:.0f} deg")
    print(f"  sagitta {abs(sag) * PIX:.3f}\" +- {err * PIX:.3f}\" ({'wraps round the galaxy' if sag_l < 0 else 'bulges toward the galaxy'}); circle about the galaxy: "
          f"L^2/8R {expct:.3f}\", exact chord formula {exact:.3f}\"; o3_vet verdict: {verdict}")
    print(f"  free-centre circle through ridge: centre offset from galaxy ({cx_ * PIX:+.2f}, {cy_ * PIX:+.2f})\" +- ({bs[:, 0].std():.2f}, {bs[:, 1].std():.2f}), "
          f"radius {cr_ * PIX:.2f} +- {bs[:, 2].std():.2f}\" (feature's mean distance from the galaxy {Rm:.2f}\")")
    # photometry on the model residual, masks grown 2 and 5 px (not into other features)
    oth = np.zeros_like(m)
    for k2 in names:
        if k2 != nm: oth |= masks[k2]
    for g_ in (2, 5):
        mm = grow(m, g_) & ~grow(oth, 1) & (rr > 0.3); avoid = grow(allm, 2) | far | (rr < 0.3)
        fl, er, nrot, sysm, fx, px = [], [], 0, [], [], []
        for i in range(NB):
            v_ = rot_vals(R[..., i], mm, avoid); nrot = len(v_); e_rot = np.std(v_) if len(v_) >= 4 else np.nan; e_pix = noise[i] * np.sqrt(mm.sum()) * 2
            f_ = R[..., i][mm].sum(); sy = max(abs(Rv1[..., i][mm].sum() - f_), abs(Rv3[..., i][mm].sum() - f_)); px.append(f_ / e_pix); sysm3 = Rv3[..., i][mm].sum() / f_ if f_ else np.nan; fx.append(sysm3)
            fl.append(f_ * UNIT); er.append(np.sqrt(np.nan_to_num(e_rot) ** 2 + e_pix ** 2 + sy ** 2) * UNIT); sysm.append(sy * UNIT)
        fl, er = np.array(fl), np.array(er); SED[(nm, g_)] = (fl, er, mm)
        print(f"  grow {g_} px ({mm.sum()} px, {nrot} rotated controls): " + "  ".join(f"{F[i]} {mag(fl[i]):.2f} S/N {fl[i] / er[i]:.1f}" for i in range(NB)))
        if g_ == 2: print("     S/N from pixel noise alone: " + " ".join(f"{F[i]} {px[i]:.0f}" for i in range(NB)) + "; galaxy model flux under the mask / feature flux: " + " ".join(f"{F[i]} {M[..., i][mm].sum() * UNIT / fl[i]:.1f}" for i in range(NB)))
        if g_ == 2: print("     fixed-shape model flux / adopted flux: " + " ".join(f"{F[i]} {fx[i]:.2f}" for i in range(NB)))
        if g_ == 2:
            ce = lambda i, j: 1.0857 * np.hypot(er[i] / fl[i], er[j] / fl[j])
            c87, c62 = col(fl[B["f087"]], fl[B["f158"]]), col(fl[B["f062"]], fl[B["f158"]])
            print(f"  colours: F087-F158 {c87:.2f} +- {ce(B['f087'], B['f158']):.2f} (galaxy r<1\" {col(gal['f087'], gal['f158']):.2f});  "
                  f"F062-F158 {c62:.2f} +- {ce(B['f062'], B['f158']):.2f} (galaxy {col(gal['f062'], gal['f158']):.2f})")
            mir = mm[::-1, ::-1]; print("  mirror (far side) residual: " + "  ".join(f"{F[i]} {R[..., i][mir].sum() * UNIT:.0f}+-{er[i]:.0f} nJy" for i in (B["f062"], B["f087"], B["f158"]))
                                        + f"   (feature F158 {fl[B['f158']]:.0f} nJy; mirror overlaps another feature: {bool((mir & allm).any())})")
            rows.append(dict(feature=nm, npx=int(m.sum()), r_mean=R_.mean(), r_min=R_.min(), r_max=R_.max(), ang_c=a_c, ang_lo=a_c + dA.min(), ang_hi=a_c + dA.max(),
                             length=Lr * PIX, axis_ratio=ar, from_tangential=tang, sagitta=abs(sag) * PIX * (1 if sag_l < 0 else -1), sagitta_err=err * PIX, bow_circle=expct, bow_exact=exact,
                             fit_dx=cx_ * PIX, fit_dy=cy_ * PIX, fit_r=cr_ * PIX, fit_r_err=bs[:, 2].std(), **{f"{F[i]}_mag": mag(fl[i]) for i in range(NB)}, **{f"{F[i]}_sn": fl[i] / er[i] for i in range(NB)},
                             c087_158=c87, c087_158_err=ce(B["f087"], B["f158"]), c062_158=c62, c062_158_err=ce(B["f062"], B["f158"])))
import csv
with open(pre + "_features.csv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader()
    for r_ in rows: wr.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r_.items()})
# ---- SED table, colours relative to F158, feature vs feature, vs outskirts, vs galaxy
print("\nSED, m_band - m_F158 (model residual; errors: pixel noise x2, rotated-control scatter where >= 4 controls exist, and the larger of two model-variant differences, in quadrature)")
def cols(fl, er): i8 = B["f158"]; return np.array([col(fl[i], fl[i8]) for i in range(NB)]), np.array([1.0857 * np.hypot(er[i] / fl[i], er[i8] / fl[i8]) if fl[i] > 0 else np.nan for i in range(NB)])
C = {}
for nm in names:
    for g_ in (2, 5):
        fl, er, _ = SED[(nm, g_)]; C[(nm, g_)] = cols(fl, er)
        print(f"  {nm} grow {g_}: " + "  ".join(f"{F[i]} {C[(nm, g_)][0][i]:+.2f}+-{C[(nm, g_)][1][i]:.2f}" for i in range(NB) if F[i] != "f158"))
floor = {nm: np.nanmax(np.abs(C[(nm, 2)][0] - C[(nm, 5)][0])) for nm in names}
print("  PSF/aperture floor (max |grow2 - grow5| colour): " + ", ".join(f"{k} {v:.2f}" for k, v in floor.items()))
rfe = np.mean([rr[masks[k]].mean() for k in names]); outsk = (np.abs(re - rfe) < 0.25) & ~grow(allm, 4) & ~far
osum = np.array([cube[..., i][outsk].sum() for i in range(NB)]); oer = []
for i in range(NB):   # scatter between 8 azimuth sectors of the outskirts region
    sec = [cube[..., i][outsk & (ang >= a) & (ang < a + 45)].sum() for a in range(-180, 180, 45)]; npx_ = [(outsk & (ang >= a) & (ang < a + 45)).sum() for a in range(-180, 180, 45)]
    oer.append(noise[i] * np.sqrt(outsk.sum()) * 2)
Co = cols(osum, np.array(oer)); Cg = cols(np.array([gal[f] for f in F]), np.zeros(NB) + 1e-9)
print(f"  outskirts (elliptical annulus {rfe - 0.25:.2f}-{rfe + 0.25:.2f}\", {outsk.sum()} px, features grown 4 px left out): " + "  ".join(f"{F[i]} {Co[0][i]:+.2f}+-{Co[1][i]:.2f}" for i in range(NB) if F[i] != "f158"))
print(f"  galaxy model r<1\": " + "  ".join(f"{F[i]} {Cg[0][i]:+.2f}" for i in range(NB) if F[i] != "f158"))
def cmp(a, b, la, lb, fl_):
    d = a[0] - b[0]; e = np.sqrt(a[1] ** 2 + b[1] ** 2 + fl_ ** 2); print(f"  {la} minus {lb}: " + "  ".join(f"{F[i]} {d[i]:+.2f} ({d[i] / e[i]:+.1f}sig)" for i in range(NB) if F[i] != "f158")); return d / e
T3 = {}
for nm in names:
    T3[nm] = cmp(C[(nm, 2)], Co, nm, "outskirts", floor[nm]); cmp(C[(nm, 2)], Cg, nm, "galaxy", floor[nm])
for i_, a in enumerate(names):
    for b in names[i_ + 1:]: cmp(C[(a, 2)], C[(b, 2)], a, b, max(floor[a], floor[b]))
# ---- ridge radius vs azimuth, all features together (w175_ridge.py style), on F062 and on F087+F106 and on all-band sum
print("\nridge radius vs azimuth (10-deg bins, r 0.40-1.80\", peak of smoothed model residual; S/N from r>4\" scatter)")
RID = {}
for lab_, img in (("F062", R[..., B["f062"]]), ("F087+F106", R[..., B["f087"]] + R[..., B["f106"]]), ("F158+F184", R[..., B["f158"]] + R[..., B["f184"]])):
    Rs = nd.gaussian_filter(img, 1.5); sg = mad(Rs[rr > 4.0]); out = []
    for a0 in range(-180, 180, 10):
        b = (ang >= a0) & (ang < a0 + 10) & (rr > 0.40) & (rr < 1.80) & ~far; rb = np.round(rr[b] / 0.05).astype(int); vals = Rs[b]
        ks = np.arange(rb.min(), rb.max() + 1); prof = np.array([vals[rb == k].mean() if (rb == k).sum() >= 2 else -np.inf for k in ks]); k = int(np.argmax(prof))
        lo, hi = max(k - 2, 0), min(k + 3, len(ks)); wgt = np.clip(prof[lo:hi], 0, None); rc = (ks[lo:hi] * 0.05 * wgt).sum() / wgt.sum() if wgt.sum() > 0 else np.nan
        out.append((a0, ks[k] * 0.05, rc, prof[k] / sg))
    RID[lab_] = np.array(out)
print("  bin start | " + " | ".join(f"{k}: r_peak r_centroid S/N" for k in RID))
for j in range(36): print(f"   {int(RID['F062'][j, 0]):+4d} | " + " | ".join(f"{RID[k][j, 1]:.2f} {RID[k][j, 2]:.2f} {RID[k][j, 3]:5.1f}" for k in RID))
with open(pre + "_ridge.csv", "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["az_bin_start_deg"] + [f"{k}_{x}" for k in RID for x in ("r_peak", "r_centroid", "sn")])
    for j in range(36): wr.writerow([int(RID["F062"][j, 0])] + [round(float(RID[k][j, x]), 3) for k in RID for x in (1, 2, 3)])
for k in ("F062", "F087+F106"):
    g = RID[k]; ok = g[:, 3] > 3; th = np.radians(g[ok, 0] + 5); r_ = g[ok, 2]; nok = int(ok.sum())
    print(f"  {k}: {nok} of 36 bins with peak S/N > 3; ridge r {r_.min():.2f}-{r_.max():.2f}\"")
    if nok < 6: continue
    rms_c = np.std(r_)
    fe = lambda p: p[0] * p[1] / np.sqrt((p[1] * np.cos(th - p[2])) ** 2 + np.sin(th - p[2]) ** 2) - r_
    best = min((least_squares(fe, [r_.max(), 0.7, t0], bounds=([0.1, 0.2, -np.pi], [5, 1.0, np.pi])) for t0 in (-1.5, -0.75, 0, 0.75, 1.5)), key=lambda s_: s_.cost); pe = best.x
    # spiral: unwrap azimuth from the largest gap in coverage
    a_s = np.sort(np.degrees(th)); gaps = np.diff(np.r_[a_s, a_s[0] + 360]); start = a_s[(np.argmax(gaps) + 1) % len(a_s)]; tu = np.radians((np.degrees(th) - start) % 360)
    out_s = []
    for sgn in (1,):
        fs = lambda p: p[0] * np.exp(p[1] * tu) - r_; ps = least_squares(fs, [r_.mean(), 0.0]).x; out_s = (ps, np.std(fs(ps)))
    print(f"     constant radius: mean {r_.mean():.2f}\", rms {rms_c:.3f}\" | ellipse centred on galaxy: a {pe[0]:.2f}\", q {pe[1]:.2f}, PA {np.degrees(pe[2]) % 180:.0f} deg (array), rms {np.std(fe(pe)):.3f}\" "
          f"| log spiral from az {start:.0f}: r0 {out_s[0][0]:.2f}\", pitch {np.degrees(np.arctan(out_s[0][1])):+.1f} deg, rms {out_s[1]:.3f}\"")
    # free-centre circle through all ridge points
    P = np.c_[r_ * np.cos(th), r_ * np.sin(th)]; A_ = np.c_[2 * P, np.ones(len(P))]; s_, *_ = np.linalg.lstsq(A_, (P ** 2).sum(axis=1), rcond=None); rc_ = np.sqrt(s_[2] + s_[0] ** 2 + s_[1] ** 2)
    print(f"     free-centre circle through all ridge points: centre ({s_[0]:+.2f}, {s_[1]:+.2f})\", radius {rc_:.2f}\", rms {np.std(np.hypot(P[:, 0] - s_[0], P[:, 1] - s_[1]) - rc_):.3f}\"")
# ---- test 1: ring coverage and gap
prim = min(names, key=lambda k: abs(rr[masks[k]].mean() - 0.79)); print(f"\nprimary arc (radius nearest the scorer's 0.79\"): {prim}")
Rs = nd.gaussian_filter(R.sum(axis=2), 1.5); sig_s = mad(Rs[rr > 4.0]); g = []
for a0 in range(-180, 180, 10):
    b = (ang >= a0) & (ang < a0 + 10) & (rr > 0.40) & (rr < 1.80) & ~far; rb = np.round(rr[b] / 0.05).astype(int); vals = Rs[b]
    g.append(max(vals[rb == k].mean() for k in np.unique(rb) if (rb == k).sum() >= 2) / sig_s)
g = np.array(g); print(f"test 1 ring: all-band summed residual, ridge S/N > 3 in {(g > 3).sum()} of 36 bins; bins below 3: {[int(a) for a, s_ in zip(range(-180, 180, 10), g) if s_ <= 3]}")
print("   per-bin peak S/N: " + " ".join(f"{s_:.0f}" for s_ in g))
mP = masks[prim]; aa = ang[mP]; ac = circ_mean(aa); dA = (aa - ac + 180) % 360 - 180; amin, amax = ac + np.percentile(dA, 5), ac + np.percentile(dA, 95); rin = np.percentile(rr[mP], 10)
gap = (rr > 0.4) & (rr < rin - 0.1) & ((ang - amin) % 360 <= (amax - amin) % 360) & ~allm
ctrl = (rr > 0.4) & (rr < rin - 0.1) & ~grow(allm, 3) & ~gap
print(f"test 1 gap: primary azimuths {amin:.0f}..{amax:.0f}, inner edge {rin:.2f}\"; gap {gap.sum()} px mean S/N {Rs[gap].mean() / sig_s if gap.sum() else float('nan'):.2f}; "
      f"control {ctrl.sum()} px {Rs[ctrl].mean() / sig_s:.2f} +- {Rs[ctrl].std() / sig_s / np.sqrt(max(ctrl.sum() / 30, 1)):.2f}")
for f in ("f062", "f087", "f158", "f184"):
    x_ = nd.gaussian_filter(R[..., B[f]], 1.5); s1 = mad(x_[rr > 4.0]); print(f"     {f}: gap {x_[gap].mean() / s1:.2f}, control {x_[ctrl].mean() / s1:.2f} +- {x_[ctrl].std() / s1 / np.sqrt(max(ctrl.sum() / 30, 1)):.2f}")
# bridges between features: mean residual S/N along the ridge annulus between consecutive features
print("   bridges (annulus between neighbouring features, F062 and F087+F106 smoothed residual S/N per pixel):")
order = sorted(names, key=lambda k: circ_mean(ang[masks[k]]))
for i_, a in enumerate(order):
    b = order[(i_ + 1) % len(order)]; A1 = ang[masks[a]]; c1 = circ_mean(A1); hi = c1 + ((A1 - c1 + 180) % 360 - 180).max(); A2 = ang[masks[b]]; c2 = circ_mean(A2); lo = c2 + ((A2 - c2 + 180) % 360 - 180).min()
    span = (lo - hi) % 360; r1, r2 = rr[masks[a]].mean(), rr[masks[b]].mean()
    if len(order) < 2: break
    reg = ((ang - hi) % 360 < span) & (rr > min(r1, r2) - 0.15) & (rr < max(r1, r2) + 0.15) & ~grow(allm, 1)
    txt = []
    if reg.sum() == 0: print(f"     {a} -> {b}: no pixels between them"); continue
    for lab_, img in (("F062", R[..., B["f062"]]), ("F087+F106", R[..., B["f087"]] + R[..., B["f106"]]), ("F158+F184", R[..., B["f158"]] + R[..., B["f184"]])):
        x_ = nd.gaussian_filter(img, 1.5); s1 = mad(x_[rr > 4.0]); txt.append(f"{lab_} mean {x_[reg].mean() / s1:.1f} max {x_[reg].max() / s1:.1f}")
    print(f"     {a} -> {b}: azimuth {hi:.0f}..{hi + span:.0f} ({span:.0f} deg), {reg.sum()} px: " + "; ".join(txt))
# ---- test 2: SIS counter-image for each feature (primary first)
print("\ntest 2: SIS counter-image (F158 model residual, 0.25\" aperture; limit = scatter of control apertures at the same radius)")
for nm in [prim] + [k for k in names if k != prim]:
    mk = masks[nm]; X = np.c_[xx[mk] - xc, yy[mk] - yc].astype(float); ww = np.clip(det[mk], 0, None); mu = np.average(X, axis=0, weights=ww)
    ev = np.linalg.eigvalsh(np.cov((X - mu).T, aweights=ww)); ar = np.sqrt(ev[1] / ev[0]); tp = rr[mk].mean(); phi = circ_mean(ang[mk]); fl2, er2, mm2 = SED[(nm, 2)]
    dphi = np.radians((ang[mk] - phi + 180) % 360 - 180); rm_ = rr[mk]; par = (np.average(rm_, weights=ww) * np.sqrt(np.average(dphi ** 2, weights=ww))) / np.sqrt(np.average((rm_ - np.average(rm_, weights=ww)) ** 2, weights=ww))
    print(f"  {nm}: moment axis ratio {ar:.1f}; polar axis ratio (tangential / radial rms extent, not PSF-corrected) {par:.1f}")
    for AR in (ar, par, 4.0, 8.0):
        beta = tp / AR; te = tp - beta; tm = te - beta; ratio = tm / tp
        if tm <= 0.1: print(f"  [{nm}{' PRIMARY' if nm == prim else ''}, AR {AR:.1f}]: counter-image inside 0.1\", untestable"); continue
        res_ = {}
        for f in ("f158", "f087", "f062"):
            img = R[..., B[f]]; cx_, cy_ = xc + tm / PIX * np.cos(np.radians(phi + 180)), yc + tm / PIX * np.sin(np.radians(phi + 180)); ap = np.hypot(xx - cx_, yy - cy_) < 0.25 / PIX
            vals = []
            for a in np.arange(0, 360, 15):
                bx, by = xc + tm / PIX * np.cos(np.radians(a)), yc + tm / PIX * np.sin(np.radians(a)); ap2 = np.hypot(xx - bx, yy - by) < 0.25 / PIX
                if abs(np.angle(np.exp(1j * np.radians(a - phi - 180)))) > np.radians(40) and not (ap2 & (grow(allm, 1) | far)).any(): vals.append(img[ap2].sum())
            sd = np.std(vals) if len(vals) > 3 else np.nan
            if not np.isfinite(sd): sd = noise[B[f]] * np.sqrt(ap.sum()) * 2
            res_[f] = (ratio * fl2[B[f]], img[ap].sum() * UNIT, sd * UNIT, len(vals), bool((ap & allm).any()))
        p, me, sd, nv, ov = res_["f158"]
        print(f"  [{nm}{' PRIMARY' if nm == prim else ''}, r {tp:.2f}\", AR {AR:.1f}{' (moment)' if AR == ar else ' (polar)' if AR == par else ''}] beta {beta:.2f}\", theta_E {te:.2f}\", counter-image r {tm:.2f}\" at array angle {(phi + 180 + 180) % 360 - 180:.0f}: "
              f"F158 predicted {p:.0f}, measured {me:.0f} +- {sd:.0f} nJy ({nv} controls{'; pixel-noise limit' if nv <= 3 else ''}) -> predicted/limit {p / sd:.1f}, measured/limit {me / sd:.1f}; "
              f"F087 pred {res_['f087'][0]:.0f} meas {res_['f087'][1]:.0f}+-{res_['f087'][2]:.0f}; F062 pred {res_['f062'][0]:.0f} meas {res_['f062'][1]:.0f}+-{res_['f062'][2]:.0f}; aperture overlaps a feature: {ov}")
# ---- test 3 summary
print("\ntest 3 (feature vs outskirts, sigma per colour incl. floor): " + "; ".join(f"{nm}: max |sig| {np.nanmax(np.abs(np.delete(T3[nm], B['f158']))):.1f}" for nm in names))
# ---- symmetry: does each feature have a partner 180 degrees away at the same radius (two-armed spiral, bisymmetric ring)?
print("\nsymmetry (180-degree partner of each feature: grow-2 mask rotated by 180 deg, model residual):")
for nm in names:
    fl, er, mm = SED[(nm, 2)]; mir = mm[::-1, ::-1]
    print(f"  {nm}: " + "  ".join(f"{F[i]} partner/feature {R[..., i][mir].sum() * UNIT / fl[i]:+.2f}" for i in (B["f062"], B["f087"], B["f106"])) + f"; partner region overlaps another feature mask: {bool((mir & allm).any())} ({int((mir & allm).sum())} of {int(mir.sum())} px)")
# ---- SIS double reading of each pair: opposite within what angle, radii -> theta_E, predicted flux ratio vs measured
print("pairs read as SIS doubles (outer image + inner image):")
for i_, a in enumerate(names):
    for b in names[i_ + 1:]:
        o, inn = (a, b) if rr[masks[a]].mean() > rr[masks[b]].mean() else (b, a); tp, tm = rr[masks[o]].mean(), rr[masks[inn]].mean()
        sep = abs((circ_mean(ang[masks[o]]) - circ_mean(ang[masks[inn]]) + 180) % 360 - 180); fo, eo, _ = SED[(o, 2)]; fi, ei, _ = SED[(inn, 2)]
        print(f"  {o} (r {tp:.2f}\") + {inn} (r {tm:.2f}\"): {180 - sep:.0f} deg from opposite; theta_E {(tp + tm) / 2:.2f}\", predicted inner/outer flux {tm / tp:.2f}; measured " +
              ", ".join(f"{F[k]} {fi[k] / fo[k]:.2f}+-{fi[k] / fo[k] * np.hypot(ei[k] / fi[k], eo[k] / fo[k]):.2f}" for k in (B["f062"], B["f087"], B["f106"], B["f158"])))
# ---- images
np.savez(pre + "_regions.npz", **masks, far=far, excl=excl, outskirts=outsk, q=q0, pa=pa0)
H, T = 40, 324; tiles = []
def gs(a, lo, hi, lab):
    im = Image.fromarray((np.clip((a - lo) / (hi - lo), 0, 1)[::-1] * 255).astype(np.uint8)).resize((T, T), Image.NEAREST); ImageDraw.Draw(im).text((3, 2), lab, fill=255); return im
for i, f in enumerate(F):
    cut = nd.gaussian_filter(R[..., i], 0.8)[c - H:c + H + 1, c - H:c + H + 1]; tiles.append(gs(cut, -4 * noise[i], 10 * noise[i], f"{f} minus elliptical model (4.45 arcsec)"))
tiles.append(gs(nd.gaussian_filter(R.sum(axis=2), 1.5)[c - H:c + H + 1, c - H:c + H + 1], -3 * sig_s, 10 * sig_s, "all-band sum, smoothed 1.5 px"))
W = Image.new("L", (T * 4, T * 2))
for k, im in enumerate(tiles): W.paste(im, (T * (k % 4), T * (k // 4)))
W.save(pre + "_model.png")
gimg = np.clip((nd.gaussian_filter(Rb, 0.8) - 0) / (12 * nsig) + 0.25, 0, 1)[c - H:c + H + 1, c - H:c + H + 1]; rgb = np.dstack([gimg] * 3); cols_ = [(1, .25, .25), (.25, 1, .25), (.35, .55, 1), (1, 1, .2), (1, .3, 1), (.3, 1, 1)]
edge = lambda m: m & ~nd.binary_erosion(m)
for j, nm in enumerate(names): rgb[edge(masks[nm])[c - H:c + H + 1, c - H:c + H + 1]] = cols_[j % 6]
im = Image.fromarray((rgb[::-1] * 255).astype(np.uint8)).resize((648, 648), Image.NEAREST); d = ImageDraw.Draw(im)
for j, nm in enumerate(names): d.text((4, 3 + 12 * j), f"{nm}", fill=tuple(int(255 * v) for v in cols_[j % 6]))
im.save(pre + "_masks.png"); print("wrote", pre + "_model.png", pre + "_masks.png", pre + "_features.csv", pre + "_ridge.csv", pre + "_regions.npz")
np.save(pre + "_resid.npy", R.astype(np.float32)); np.save(pre + "_centre.npy", np.array([xc, yc]))

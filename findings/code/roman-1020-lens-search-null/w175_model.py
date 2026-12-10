"""w175 follow-up tests 1-2 (o3/w175_followup_rule.md): smooth elliptical-profile model subtraction, arc-galaxy
connection, and the counter-image an SIS would predict. Also freezes the SED regions for test 3.

Usage: python -I w175_model.py <stamps.npz> <key> <out_prefix>
Stamp: 215x215 px, 0.056"/px, channels F158, F106, F087. Array frame: angle = atan2(y - c, x - c), y up in the panels.
Writes <out_prefix>_resid.png (data, model residual per band), <out_prefix>_regions.npz (masks, shift), prints numbers.
"""
import sys, numpy as np
from scipy import ndimage as nd
from PIL import Image, ImageDraw
npz, key, pre = sys.argv[1:4]
PIX = 0.056; Z = np.nan_to_num(np.load(npz)[key]).astype(float); n = Z.shape[0]; c = n // 2
yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * PIX; names = ("F158", "F106", "F087")
s = nd.gaussian_filter(Z[..., 0], 2); py, px = np.unravel_index(np.argmax(np.where(rr < 0.5, s, -np.inf)), s.shape); shift = (c - py, c - px)
cube = np.dstack([nd.shift(Z[..., i], shift, order=1) for i in range(3)])
cube -= np.array([np.median(cube[..., i][rr > 4.0]) for i in range(3)])
mad = lambda a: 1.4826 * np.median(np.abs(a - np.median(a)))
noise = np.array([mad(cube[..., i][rr > 4.0]) for i in range(3)])
ang = np.degrees(np.arctan2(yy - c, xx - c))
# arc masks exactly as in o3_vet.py (antisymmetric F087+F106 residual, S/N > 3, largest piece in the window)
res = cube - cube[::-1, ::-1]; det = nd.gaussian_filter(res[..., 1] + res[..., 2], 1.5); nsig = mad(det[rr > 4.0])
def piece(r0, r1, a0, a1):
    win = (rr > r0) & (rr < r1) & ((ang - a0) % 360 <= (a1 - a0) % 360); lab, nl = nd.label((det > 3 * nsig) & win)
    return lab == 1 + int(np.argmax(nd.sum(np.ones_like(det), lab, range(1, nl + 1))))
clip = piece(0.6, 1.7, 40, 140); wide = piece(0.6, 2.6, 20, 160); hook = wide & ~clip
# galaxy shape from the second moments of F158 light at r < 0.8"
m = (rr < 0.8); w = np.clip(cube[..., 0][m], 0, None); dx, dy = (xx[m] - c), (yy[m] - c)
cxx, cyy, cxy = (w * dx * dx).sum() / w.sum(), (w * dy * dy).sum() / w.sum(), (w * dx * dy).sum() / w.sum()
l1, l2 = np.linalg.eigvalsh([[cxx, cxy], [cxy, cyy]])[::-1]; q = np.sqrt(l2 / l1); pa = 0.5 * np.arctan2(2 * cxy, cxx - cyy)
u = (xx - c) * np.cos(pa) + (yy - c) * np.sin(pa); v = -(xx - c) * np.sin(pa) + (yy - c) * np.cos(pa); re = np.hypot(u, v / q) * PIX
print(f"galaxy shape (F158, r<0.8\"): axis ratio {q:.2f}, PA {np.degrees(pa):.0f} deg (array frame)")
# other sources: F158 > 5 sigma outside 2.6" after a first-pass model, grown by 3 px
grow = lambda mk, k: nd.binary_dilation(mk, iterations=k)
excl = grow(wide, 3) | grow(wide[::-1, ::-1], 3)
def model(img, ex):
    rb = np.round(re / PIX).astype(int); out = np.zeros_like(img); ok = ~ex
    prof = np.array([np.median(img[(rb == b) & ok]) if ((rb == b) & ok).sum() > 5 else np.nan for b in range(rb.max() + 1)])
    prof = np.where(np.isfinite(prof), prof, np.interp(np.arange(len(prof)), np.flatnonzero(np.isfinite(prof)), prof[np.isfinite(prof)]))
    return prof[rb]
first = cube[..., 0] - model(cube[..., 0], excl); others = grow((nd.gaussian_filter(first, 1) > 5 * noise[0] / 2) & (rr > 2.7), 3)
excl = excl | others
M = np.dstack([model(cube[..., i], excl) for i in range(3)]); R = cube - M
# test 1: is the arc connected to the galaxy? residual S/N (smoothed, per band and summed) in the gap between r = 0.7"
# and the arc's inner edge, along the arc's azimuths; compare with the same radii elsewhere (excluding arc/hook/mirror)
Rs = nd.gaussian_filter(R.sum(axis=2), 1.5); sig_s = mad(Rs[rr > 4.0])
aa = ang[clip]; amin, amax = np.percentile(aa, 5), np.percentile(aa, 95); rin = np.percentile(rr[clip], 10)
gap = (rr > 0.7) & (rr < rin - 0.1) & ((ang - amin) % 360 <= (amax - amin) % 360) & ~wide
ctrl = (rr > 0.7) & (rr < rin - 0.1) & ~excl & ~gap
print(f"test 1: arc azimuths {amin:.0f}-{amax:.0f} deg, inner edge {rin:.2f}\"; gap region {gap.sum()} px: mean residual S/N "
      f"{Rs[gap].mean() / sig_s:.2f} (control at the same radii elsewhere {Rs[ctrl].mean() / sig_s:.2f} +- {Rs[ctrl].std() / sig_s / np.sqrt(max(ctrl.sum() / 30, 1)):.2f})")
for nm, mk in (("arc (clipped)", clip), ("hook", hook)):
    print(f"   {nm}: {mk.sum()} px, summed residual S/N {R.sum(axis=2)[mk].sum() / (np.sqrt(mk.sum()) * np.sqrt((noise ** 2).sum()) * 2):.0f}")
# ring check: residual in an elliptical annulus at the arc's radius, by 30-deg azimuth bin (arc/hook bins marked)
rarc = rr[clip].mean(); ann = (np.abs(rr - rarc) < 0.2) & ~others
print(f"ring check, annulus {rarc - 0.2:.2f}-{rarc + 0.2:.2f}\": mean summed-residual S/N per pixel by azimuth bin (* = contains arc/hook)")
line = []
for a0 in range(-180, 180, 30):
    b = ann & (ang >= a0) & (ang < a0 + 30); star = "*" if (b & wide).any() else " "
    line.append(f"{a0:+4d}{star}{Rs[b].mean() / sig_s:5.1f}")
print("   " + " | ".join(line))
# test 2: SIS counter-image. Tangential stretch ~ axis ratio of the arc (round source assumed); theta+ = arc radius.
phi = np.degrees(np.angle(np.exp(1j * np.radians(aa)).mean()))
for lab_, mk in (("clipped", clip), ("wide", wide)):
    X = np.c_[xx[mk] - c, yy[mk] - c].astype(float); ww = np.clip(det[mk], 0, None); mu = np.average(X, axis=0, weights=ww)
    ev = np.linalg.eigvalsh(np.cov((X - mu).T, aweights=ww)); ar = np.sqrt(ev[1] / ev[0]); tp = rr[mk].mean(); f158 = R[..., 0][mk].sum()
    for AR in (2.0, ar, 4.0):
        beta = tp / AR; te = tp - beta; tm = te - beta; ratio = tm / tp
        if tm <= 0.1: print(f"test 2 [{lab_}, AR {AR:.1f}]: counter-image inside 0.1\", untestable"); continue
        cx_, cy_ = c + tm / PIX * np.cos(np.radians(phi + 180)), c + tm / PIX * np.sin(np.radians(phi + 180))
        ap = np.hypot(xx - cx_, yy - cy_) < 0.25 / PIX; pred = ratio * f158
        meas = R[..., 0][ap].sum()
        # noise: same aperture at the same radius, other azimuths away from arc/hook/mirror/others
        vals = []
        for a in np.arange(0, 360, 15):
            bx, by = c + tm / PIX * np.cos(np.radians(a)), c + tm / PIX * np.sin(np.radians(a)); ap2 = np.hypot(xx - bx, yy - by) < 0.25 / PIX
            if abs(np.angle(np.exp(1j * np.radians(a - phi - 180)))) > np.radians(40) and not (ap2 & (wide | others)).any(): vals.append(R[..., 0][ap2].sum())
        sd = np.std(vals) if len(vals) > 3 else np.nan
        print(f"test 2 [{lab_} mask, arc F158 {f158:.1f}, r {tp:.2f}\", AR {AR:.1f}{' (measured)' if AR == ar else ''}]: beta {beta:.2f}\", theta_E {te:.2f}\", "
              f"counter-image at r {tm:.2f}\" PA {(phi + 180) % 360:.0f}: predicted F158 {pred:.1f}, measured {meas:.1f} +- {sd:.1f} ({len(vals)} control apertures); "
              f"predicted/limit {pred / sd:.1f} sigma")
np.savez(pre + "_regions.npz", clip=clip, wide=wide, hook=hook, mirror=wide[::-1, ::-1], others=others, excl=excl, shift=np.array(shift),
         outskirts=(np.abs(rr - rr[wide].mean()) < 0.3) & ~grow(wide, 4) & ~grow(wide[::-1, ::-1], 4) & ~others, q=q, pa=pa)
H = 50; tiles = []
for i, nm in enumerate(names):
    for img, lab_ in ((cube[..., i], nm + " data"), (R[..., i], nm + " minus elliptical model")):
        cut = nd.gaussian_filter(img, 0.8)[c - H:c + H + 1, c - H:c + H + 1]; lo, hi = (-2 * noise[i], 25 * noise[i]) if "data" in lab_ else (-4 * noise[i], 8 * noise[i])
        im = Image.fromarray((np.sqrt(np.clip((cut - lo) / (hi - lo), 0, 1))[::-1] * 255).astype(np.uint8)).resize((303, 303), Image.LANCZOS)
        ImageDraw.Draw(im).text((3, 2), lab_, fill=255); tiles.append(im)
W = Image.new("L", (303 * 2, 303 * 3))
for k, im in enumerate(tiles): W.paste(im, (303 * (k % 2), 303 * (k // 2)))
W.save(pre + "_resid.png"); print("wrote", pre + "_resid.png", pre + "_regions.npz")

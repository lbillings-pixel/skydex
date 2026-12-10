"""Vet one lens candidate on its three-band zoom stamp (generalised from o3_v006.py + the sagitta part of o3_v006b.py).

Usage: python -I o3_vet.py <stamps.npz> <key> <label> <r_min> <r_max> <ang_min> <ang_max> <cal> <cat_colour> <overlay.png>
key: stamp name, e.g. c0002 (215x215 px, 0.056"/px, channels F158, F106, F087). Angles in degrees, array frame
(atan2(y - c, x - c); y is up in the displayed panels). cal: nJy per data unit (median of o3_score's cal, ~68; approximate).
Steps: recentre on the F158 peak; residual = cube - its 180-degree rotation (removes the symmetric galaxy light);
feature = largest connected S/N > 3 piece of the smoothed F087+F106 residual inside the radius/angle window;
colour of feature vs galaxy (r < 1"); far-side flux above the galaxy's radial profile; ridge-line sagitta vs the bow a
circle centred on the galaxy would have. Verdict on curvature: 'inconclusive' when the expected bow < 3 x the error.
"""
import sys, numpy as np
from scipy import ndimage as nd
from PIL import Image
npz, key, label = sys.argv[1], sys.argv[2], sys.argv[3]
r0, r1, a0, a1, cal, catcol = (float(x) for x in sys.argv[4:10]); ovl = sys.argv[10]
PIX = 0.056; cube = np.nan_to_num(np.load(npz, allow_pickle=True)[key]); n = cube.shape[0]; c = n // 2
yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * PIX
s = nd.gaussian_filter(cube[..., 0], 2); py, px = np.unravel_index(np.argmax(np.where(rr < 0.5, s, -np.inf)), s.shape)
cube = np.dstack([nd.shift(cube[..., i], (c - py, c - px), order=1) for i in range(3)])
res = cube - cube[::-1, ::-1, :]
mad = lambda a: 1.4826 * np.median(np.abs(a - np.median(a)))
bg = [mad(res[..., i][rr > 4.0]) / np.sqrt(2) for i in range(3)]
det = nd.gaussian_filter(res[..., 1] + res[..., 2], 1.5); nsig = mad(det[rr > 4.0])
ang_all = np.degrees(np.arctan2(yy - c, xx - c)); da = (ang_all - a0) % 360; win = (rr > r0) & (rr < r1) & (da <= (a1 - a0) % 360)
lab, nl = nd.label((det > 3 * nsig) & win)
if nl == 0: print(label, "no S/N>3 feature in the window"); sys.exit()
arc = lab == 1 + int(np.argmax(nd.sum(np.ones_like(det), lab, range(1, nl + 1)))); mir = arc[::-1, ::-1]
ang = np.degrees(np.arctan2(yy[arc] - c, xx[arc] - c)); R = rr[arc]; dA = (ang - a0) % 360
print(f"{label}: feature {arc.sum()} px; radius {R.mean():.2f}\" ({R.min():.2f}-{R.max():.2f}); angle {np.degrees(np.angle(np.exp(1j * np.radians(ang)).mean())):.0f} deg "
      f"(window offsets {dA.min():.0f}-{dA.max():.0f} of {(a1 - a0) % 360:.0f})")
touch = [nm for nm, hit in (("r_min", R.min() < r0 + 0.04), ("r_max", R.max() > r1 - 0.04), ("ang_min", dA.min() < 3), ("ang_max", dA.max() > (a1 - a0) % 360 - 3)) if hit]
print("  WARNING: mask touches the window at " + ", ".join(touch) if touch else "  mask clear of the window edges")
# background per band (median of the stamp border, r > 4") is subtracted before the galaxy-colour sum (added 2026-12-10)
cube = cube - np.array([np.median(cube[..., i][rr > 4.0]) for i in range(3)])
def excess(img, reg):
    rb = np.round(rr / PIX).astype(int); ok = ~(arc | mir); prof = np.zeros(rb.max() + 1)
    for b_ in np.unique(rb[reg]): prof[b_] = np.median(img[(rb == b_) & ok])
    return (img[reg] - prof[rb[reg]]).sum()
names = ("F158", "F106", "F087"); f, L = {}, {}
for i, nm in enumerate(names):
    f[nm] = res[..., i][arc].sum(); L[nm] = cube[..., i][rr < 1.0].sum(); e = bg[i] * np.sqrt(arc.sum()) * 2.0
    print(f"  {nm}: feature {f[nm]:8.1f} +- {e:5.1f}   far side above profile {excess(cube[..., i], mir):7.1f} +- {e:5.1f}")
col = lambda a, b: -2.5 * np.log10(a / b) if a > 0 and b > 0 else float("nan")
print(f"  colour F087-F158: feature {col(f['F087'], f['F158']):.2f}  galaxy(<1\") {col(L['F087'], L['F158']):.2f}  (catalogue {catcol:.2f})")
print(f"  feature F158 ~{31.4 - 2.5 * np.log10(max(f['F158'], 1e-9) * cal):.1f} mag (approximate cal {cal:.0f} nJy/unit)")
ys, xs = np.nonzero(arc); w = np.clip(det[ys, xs], 0, None); X = np.c_[xs - c, ys - c].astype(float); mu = np.average(X, axis=0, weights=w)
u = np.linalg.eigh(np.cov((X - mu).T, aweights=w))[1][:, 1]; v = np.array([-u[1], u[0]]); t = (X - mu) @ u; q = (X - mu) @ v
bins = np.linspace(t.min(), t.max(), 9); tc, qc = [], []
for lo, hi in zip(bins[:-1], bins[1:]):
    s_ = (t >= lo) & (t < hi)
    if w[s_].sum() > 0: tc.append(np.average(t[s_], weights=w[s_])); qc.append(np.average(q[s_], weights=w[s_]))
tc, qc = np.array(tc), np.array(qc); cf = np.polyfit(tc, qc, 2); Lr = tc.max() - tc.min(); sag = -cf[0] * (Lr / 2) ** 2
toward = np.sign(-(mu @ v)) if (mu @ v) != 0 else 1; sag_l = sag * toward
err = np.std(qc - np.polyval(cf, tc)) / np.sqrt(len(tc)) * 2; Rm = np.hypot(*mu) * PIX; expct = (Lr * PIX) ** 2 / (8 * Rm)
el = np.sqrt(max(np.linalg.eigvalsh(np.cov((X - mu).T, aweights=w))[::-1][0], 1e-9) / max(np.linalg.eigvalsh(np.cov((X - mu).T, aweights=w))[0], 1e-9))
tang = np.degrees(abs(np.angle(np.exp(1j * (np.arctan2(u[1], u[0]) - np.arctan2(mu[1], mu[0]) - np.pi / 2)) ** 2) / 2))
print(f"  shape: length {Lr * PIX:.2f}\", axis ratio {el:.1f}, angle from tangential {tang:.0f} deg")
print(f"  sagitta {abs(sag) * PIX:.3f}\" +- {err * PIX:.3f}\" ({'wraps round the galaxy' if sag_l < 0 else 'bulges toward the galaxy'}); "
      f"circle about the galaxy would give {expct:.3f}\"")
if expct < 3 * err * PIX: verdict = "inconclusive (expected bow < 3 x error)"
elif sag_l < 0 and abs(abs(sag) * PIX - expct) < 2 * err * PIX + 0.3 * expct: verdict = "consistent with an arc about the galaxy"
elif abs(sag) * PIX < expct - 2 * err * PIX: verdict = "straighter than an arc about the galaxy"
else: verdict = "curved, but not as an arc about the galaxy"
print("  curvature verdict:", verdict)
g = res[..., 1] + res[..., 2]; g = np.clip((g - np.median(g)) / (5 * nsig) + 0.3, 0, 1)
rgb = np.dstack([g, g, g]); rgb[arc] = [1, 0.2, 0.2]; rgb[mir] = rgb[mir] * [0.4, 0.4, 1]
Image.fromarray((rgb[::-1] * 255).astype(np.uint8)).resize((430, 430), Image.NEAREST).save(ovl)

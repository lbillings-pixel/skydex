"""w175 follow-up test 3 (o3/w175_followup_rule.md): seven-band SED of the arc vs the hook, the galaxy outskirts at the
same radius and the galaxy itself, using the regions frozen by w175_model.py from the three-band data.

Usage: python -I w175_sed.py <stamps7.npz> <key> <stamps3.npz> <regions.npz> <ra> <dec> <out_prefix>
- Same recentring shift as the regions; background = border median (r > 4") per band.
- Calibration check: host flux in r < 3" (other sources masked) vs the L4 catalogue kron flux for each band
  (o3/cat/<cell>_<band>.parquet); the data are taken as MJy/sr (73.7 nJy per unit for 0.056" pixels) if the ratios agree.
- Arc/hook fluxes from the elliptical-model residual (same model as w175_model.py, built per band); errors from the
  scatter of the same region rotated to other azimuths (avoids arc, hook, mirror, other sources) plus pixel noise.
- PSF floor: colours from masks grown by 2 px and by 5 px; their difference bounds aperture/PSF effects.
"""
import sys, numpy as np, pandas as pd
from scipy import ndimage as nd
from PIL import Image, ImageDraw
s7, key, s3, regp, ra0, dec0, pre = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
PIX, UNIT = 0.056, 1e6 * (0.056 / 206265) ** 2 * 1e9          # nJy per (MJy/sr) per pixel
D = np.load(s7, allow_pickle=True); Z = np.nan_to_num(D[key]).astype(float); F = [str(f) for f in D["filters"]]
Z3 = np.nan_to_num(np.load(s3)[key]).astype(float); G = np.load(regp)
print("filters", F, "| F158 identical to the 3-band stamp:", bool(np.allclose(Z[..., F.index("f158")], Z3[..., 0])))
n = Z.shape[0]; c = n // 2; yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * PIX; ang = np.degrees(np.arctan2(yy - c, xx - c))
shift = tuple(G["shift"]); cube = np.dstack([nd.shift(Z[..., i], shift, order=1) for i in range(len(F))])
cube -= np.array([np.median(cube[..., i][rr > 4.0]) for i in range(len(F))])
mad = lambda a: 1.4826 * np.median(np.abs(a - np.median(a))); noise = np.array([mad(cube[..., i][rr > 4.0]) for i in range(len(F))])
clip, wide, hook, mirror, others, excl, outsk = (G[k] for k in ("clip", "wide", "hook", "mirror", "others", "excl", "outskirts"))
q, pa = float(G["q"]), float(G["pa"])
u = (xx - c) * np.cos(pa) + (yy - c) * np.sin(pa); v = -(xx - c) * np.sin(pa) + (yy - c) * np.cos(pa); re = np.hypot(u, v / q) * PIX
def model(img, ex):
    rb = np.round(re / PIX).astype(int); ok = ~ex
    prof = np.array([np.median(img[(rb == b) & ok]) if ((rb == b) & ok).sum() > 5 else np.nan for b in range(rb.max() + 1)])
    good = np.isfinite(prof); prof = np.where(good, prof, np.interp(np.arange(len(prof)), np.flatnonzero(good), prof[good])); return prof[rb]
R = np.dstack([cube[..., i] - model(cube[..., i], excl) for i in range(len(F))])
# calibration check against the catalogue
cell = "327m50x34y73"; print("calibration: stamp aperture sums (data x 73.7 nJy/unit) vs catalogue fixed-aperture fluxes of the host")
cal = []
for i, f in enumerate(F):
    cat = pd.read_parquet(f"o3/cat/{cell}_{f}.parquet")[["ra_centroid", "dec_centroid", "kron_flux", "aper08_flux", "aper16_flux"]].dropna()
    d = np.hypot((cat.ra_centroid - ra0) * np.cos(np.radians(dec0)), cat.dec_centroid - dec0) * 3600; j = d.idxmin()
    st = {rad: cube[..., i][rr < rad].sum() * UNIT for rad in (8 * PIX, 16 * PIX, 0.8, 1.6)}
    r_px, r_as = st[16 * PIX] / cat.aper16_flux[j], st[1.6] / cat.aper16_flux[j]; cal.append(r_px)
    print(f"   {f}: match {d[j]:.2f}\", aper08 {cat.aper08_flux[j]:.0f}, aper16 {cat.aper16_flux[j]:.0f} nJy; stamp/aper16 if radius 16 px {r_px:.3f}, "
          f"if 1.6\" {r_as:.3f}; stamp/aper08 if 8 px {st[8 * PIX] / cat.aper08_flux[j]:.3f}, if 0.8\" {st[0.8] / cat.aper08_flux[j]:.3f}")
print(f"   stamp/aper16 (16 px reading) across bands: {np.min(cal):.3f}-{np.max(cal):.3f}; a common offset does not change colours, a band-to-band spread does")
grow = lambda mk, k: nd.binary_dilation(mk, iterations=k) & ~others
def phot(img, mk): return img[mk].sum() * UNIT
def rot_err(i, mk, img):
    """scatter of the region's sum when rotated about the centre to azimuths away from the arc/hook/mirror (model residual)."""
    vals = []
    for a in range(30, 360, 20):
        m2 = nd.rotate(mk.astype(float), a, reshape=False, order=0) > 0.5
        if (m2 & (grow(wide, 2) | grow(mirror, 2) | others)).any(): continue
        vals.append(img[m2].sum() * UNIT)
    return (np.std(vals) if len(vals) >= 4 else np.nan), len(vals)
regions = {"arc": clip, "hook": hook}
out = {}
for g_ in (2, 5):
    for nm, mk in regions.items():
        mm = grow(mk, g_) & ~regions["hook" if nm == "arc" else "arc"]
        fl = np.array([phot(R[..., i], mm) for i in range(len(F))]); er = []
        for i in range(len(F)):
            e_rot, nrot = rot_err(i, mm, R[..., i]); e_pix = noise[i] * np.sqrt(mm.sum()) * 2 * UNIT; er.append(np.hypot(np.nan_to_num(e_rot), e_pix))
        out[(nm, g_)] = (fl, np.array(er), nrot)
# outskirts (galaxy light at the arc's radius) and galaxy, from the data (background-subtracted), not the residual
gal_in = (rr < 0.5); gal_1 = (rr < 1.0) & ~others
ref = {"outskirts": np.array([phot(cube[..., i], outsk) for i in range(len(F))]), "galaxy r<0.5\"": np.array([phot(cube[..., i], gal_in) for i in range(len(F))]),
       "galaxy r<1\"": np.array([phot(cube[..., i], gal_1) for i in range(len(F))])}
ref_err = {"outskirts": np.array([noise[i] * np.sqrt(outsk.sum()) * 2 * UNIT for i in range(len(F))])}
ab = lambda fl: np.where(fl > 0, 31.4 - 2.5 * np.log10(np.clip(fl, 1e-9, None)), np.nan)
k158 = F.index("f158")
print("\nAB magnitudes (nJy -> AB) and colours relative to F158 (m_band - m_F158); arc/hook from the model residual")
print("region".ljust(22) + "".join(f"{f:>16}" for f in F))
def row(nm, fl, er=None):
    m = ab(fl); col = m - m[k158]
    if er is not None:
        ecol = 1.0857 * np.hypot(er / np.abs(fl), er[k158] / abs(fl[k158]))
        print(nm.ljust(22) + "".join(f"{m[i]:7.2f}({col[i]:+.2f}+-{ecol[i]:.2f})" if i != k158 else f"{m[i]:16.2f}" for i in range(len(F))))
        return col, ecol
    print(nm.ljust(22) + "".join(f"{m[i]:7.2f}({col[i]:+.2f})     " if i != k158 else f"{m[i]:16.2f}" for i in range(len(F)))); return col, None
C = {}
for (nm, g_), (fl, er, nrot) in out.items(): C[(nm, g_)] = row(f"{nm} (grow {g_}px, {nrot} rot)", fl, er)
C["outskirts"] = row("outskirts", ref["outskirts"], ref_err["outskirts"])
for nm in ("galaxy r<0.5\"", "galaxy r<1\""): C[nm] = row(nm, ref[nm])
floor = np.nanmax(np.abs(C[("arc", 2)][0] - C[("arc", 5)][0]))
print(f"\nPSF/aperture floor: max |colour(grow 2) - colour(grow 5)| for the arc = {floor:.2f} mag")
print("arc minus comparison, per colour (m_band - m_F158), in units of the combined error (floor added in quadrature):")
for cmp in ("hook", "outskirts", "galaxy r<1\""):
    a, ea = C[("arc", 2)]; b, eb = C[(cmp, 2)] if cmp == "hook" else C[cmp]; eb = eb if eb is not None else np.zeros_like(b)
    z = (a - b) / np.sqrt(ea ** 2 + eb ** 2 + floor ** 2)
    print(f"   vs {cmp:<12}" + "".join(f"  {F[i]}: {a[i] - b[i]:+.2f} ({z[i]:+.1f}sig)" for i in range(len(F)) if i != k158))
# plot: f_nu normalised at F158
lam = np.array([int(f[1:]) / 100 for f in F]); W_, H_ = 700, 420; im = Image.new("RGB", (W_, H_), "white"); d = ImageDraw.Draw(im)
def px_(l, y): return 60 + (l - 0.55) / (2.2 - 0.55) * (W_ - 80), H_ - 40 - (y + 0.2) / 2.2 * (H_ - 70)
for nm, colr, fl in (("arc", (200, 30, 30), out[("arc", 2)][0]), ("hook", (230, 140, 0), out[("hook", 2)][0]), ("outskirts", (30, 90, 200), ref["outskirts"]),
                     ("galaxy r<1\"", (80, 80, 80), ref["galaxy r<1\""])):
    y = fl / fl[k158]; pts = [px_(l, v) for l, v in zip(lam, y)]; d.line(pts, fill=colr, width=2)
    for p in pts: d.ellipse([p[0] - 3, p[1] - 3, p[0] + 3, p[1] + 3], fill=colr)
    d.text((pts[-1][0] - 60, pts[-1][1] - 14), nm, fill=colr)
d.line([px_(0.55, 0), px_(2.2, 0)], fill=(200, 200, 200)); d.line([px_(0.55, 1), px_(2.2, 1)], fill=(220, 220, 220))
for l in lam: d.text((px_(l, -0.2)[0] - 10, H_ - 30), f"{l:.2f}", fill="black")
d.text((10, 8), "w175: f_nu / f_nu(F158) vs wavelength (micron); arc/hook from model residual", fill="black"); im.save(pre + "_sed.png"); print("wrote", pre + "_sed.png")

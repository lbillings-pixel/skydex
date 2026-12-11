"""Five-band cutout frames of one candidate for the Skydex page (2026-12-11): the deepest single-visit L3 stamp per band
(101 x 101 px of 55 mas = 5.56" square), all bands on ONE surface-brightness scale (MJy/sr, one asinh stretch, softening 12x the median stamp noise), so the
brightness differences between frames are the source's real colours (the PSF widens to the red, which also lowers the
peak in F184). Skycell grid orientation: north up, east left (within ~2 deg at these positions). 512 x 512 WebP, no
metadata. Prints the visit, date, exposure and forced flux of each frame.
Usage: python -I pf_cutout.py <stamp_dir> <name> pf/forced4_visits.csv <out_dir>"""
import os, sys
import numpy as np, pandas as pd
from PIL import Image

sdir, name, visf, odir = sys.argv[1:5]
os.makedirs(odir, exist_ok=True)
z = np.load(os.path.join(sdir, name + ".npz"))
V = pd.read_csv(visf, dtype={"visit": str})
V = V[(V.name == name) & V.flux.notna()]
BANDS = ["f087", "f106", "f129", "f158", "f184"]
sel = {}
for b in BANDS:
    vb = V[V["filter"] == b].sort_values("exptime", ascending=False)
    vb = vb[[f"{b}_{v}" in z.files for v in vb.visit]]
    r = vb.iloc[0]
    im = z[f"{b}_{r.visit}"].astype(float)
    sel[b] = (r, np.nan_to_num(im - np.nanmedian(im)))
noise = {b: 1.4826 * np.median(np.abs(im - np.median(im))) for b, (r, im) in sel.items()}
nref = float(np.median(list(noise.values())))
soft = 12 * nref  # moderately linear, so the frames show the flux ratios between bands
peak = max(float(im[45:56, 45:56].max()) for r, im in sel.values())
lo, hi = np.arcsinh(-2 * nref / soft), np.arcsinh(peak / soft)
for b in BANDS:
    r, im = sel[b]
    u8 = (np.clip((np.arcsinh(im / soft) - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)[::-1]  # row 0 = south: flip so north is up
    Image.fromarray(u8).resize((512, 512), Image.BICUBIC).convert("RGB").save(os.path.join(odir, f"{b}.webp"), "WEBP", quality=82, method=6)
    print(f"{b}: visit {r.visit} {r.date} exptime {r.exptime:.0f} s; forced flux {r.flux:.0f} +- {r.err:.0f} nJy (S/N {r.snr:.0f}); "
          f"stamp noise {noise[b]:.4f} MJy/sr; size {os.path.getsize(os.path.join(odir, f'{b}.webp'))} bytes")
print(f"common stretch: asinh(I / {soft:.4f} MJy/sr), black at -2 x {nref:.4f}, white at the brightest band's peak {peak:.3f} MJy/sr")

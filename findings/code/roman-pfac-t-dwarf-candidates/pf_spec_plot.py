"""Figure of 41y66_311's prism spectrum for the Skydex page, from the saved per-program spectra only
(pf/spec311/unblind/spec311_roll*.csv; the unblinding script is never rerun). Each panel: data with 1-sigma noise
(blank-aperture MAD), the best T standard and the best non-T template, each scaled by its own least-squares factor over
950-1750 nm (the fit range, shaded), as in pf_spec_classify. Writes pf/spec311/spec311.webp (<= 150 KB).
Usage: python -I pf_spec_plot.py"""
import io, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pf_spec_classify as K

LAB = {"1088": "program 1088, 2026-10-17, 2 x 190 s", "1084": "program 1084, 2026-12-06, 6 x 699 s"}
rolls = {rl: pd.read_csv(f"pf/spec311/unblind/spec311_roll{rl}.csv") for rl in ("1088", "1084")}
R = K.fit(rolls, 25.0, {"1084": 13.2, "1088": 7.0})
bT, bN = R["scopes"]["all"]["best_T"], R["scopes"]["all"]["best_nonT"]
fig, axs = plt.subplots(2, 1, figsize=(7.2, 6.2), sharex=True)
for ax, (rl, C) in zip(axs, rolls.items()):
    C = C[(C.lam >= 850) & (C.lam <= 1800)]
    ax.axvspan(950, 1750, color="0.93", zorder=0)
    ax.axhline(0, color="0.6", lw=0.6)
    ax.errorbar(C.lam, C.f / 1000, C.sig / 1000, fmt="o", ms=2.5, color="k", lw=0.6, label=f"41y66_311, {LAB[rl]}")
    T = K.templates(C.lam.values); fit = (C.lam >= 950) & (C.lam <= 1750) & np.isfinite(C.f)
    for n, col, lab in ((bT, "#c0392b", f"SpeX {bT.replace('.0', '')} standard"), (bN, "#2471a3", f"best non-T: SpeX {bN.replace('.0', '')}")):
        t = T[n]; ok = fit & np.isfinite(t); w = 1 / C.sig[ok] ** 2
        a = (w * C.f[ok] * t[ok]).sum() / (w * t[ok] ** 2).sum()
        ax.plot(C.lam, a * t / 1000, color=col, lw=1.3, label=lab)
    ax.set_ylabel("f_nu (uJy)"); ax.legend(fontsize=7.5, loc="upper right", frameon=False)
axs[-1].set_xlabel("wavelength (nm)")
fig.suptitle("Roman WFI prism spectrum of 41y66_311 (shaded: fitted range)", fontsize=10)
plt.tight_layout()
buf = io.BytesIO(); plt.savefig(buf, dpi=110, format="png"); buf.seek(0)
im = Image.open(buf).convert("RGB")
for q in (85, 75, 65):
    im.save("pf/spec311/spec311.webp", "WEBP", quality=q)
    if os.path.getsize("pf/spec311/spec311.webp") <= 150 * 1024: break
print(f"wrote pf/spec311/spec311.webp ({os.path.getsize('pf/spec311/spec311.webp') / 1024:.0f} KB, {im.size[0]}x{im.size[1]}); best T {bT}, best non-T {bN}")

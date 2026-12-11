"""S11 figure (copy of pf/spec2/post/plot2.py with pf/spec3 paths) of one candidate's prism spectrum (copy of pf_spec_plot.py generalised): reads only the saved per-program spectra
pf/spec3/t<tag>/unblind/spec<tag>_roll*.csv and the unblinding log (exposure counts); the unblinding script is never rerun.
Usage (from the roman-survey folder): python -I pf/spec3/post/plot2.py <tag> <name> <roll:snr,...> -> pf/spec3/post/spec<tag>.webp"""
import io, os, re, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
sys.path.insert(0, "tools")
import pf_spec_classify as K

TAG, NAME = sys.argv[1], sys.argv[2]
SNR = {k: float(v) for k, v in (x.split(":") for x in sys.argv[3].split(","))}
log = open(f"pf/spec3/t{TAG}/unblind{TAG}_log.txt", encoding="utf-8").read()
nexp = {rl: int(re.search(rf"^  roll {rl}: (\d+) exposures;", log, re.M).group(1)) for rl in SNR}
LAB = {"1088": f"program 1088, 2026-10-17, {nexp['1088']} x 190 s", "1084": f"program 1084, 2026-12-06, {nexp['1084']} x 699 s"}
rolls = {rl: pd.read_csv(f"pf/spec3/t{TAG}/unblind/spec{TAG}_roll{rl}.csv") for rl in ("1088", "1084")}
R = K.fit(rolls, 25.0, SNR)
bT, bN = R["scopes"]["all"]["best_T"], R["scopes"]["all"]["best_nonT"]
fig, axs = plt.subplots(2, 1, figsize=(7.2, 6.2), sharex=True)
for ax, (rl, C) in zip(axs, rolls.items()):
    C = C[(C.lam >= 850) & (C.lam <= 1800)]
    ax.axvspan(950, 1750, color="0.93", zorder=0)
    ax.axhline(0, color="0.6", lw=0.6)
    ax.errorbar(C.lam, C.f / 1000, C.sig / 1000, fmt="o", ms=2.5, color="k", lw=0.6, label=f"{NAME}, {LAB[rl]}")
    T = K.templates(C.lam.values); fit = (C.lam >= 950) & (C.lam <= 1750) & np.isfinite(C.f)
    for n, col, lab in ((bT, "#c0392b", f"SpeX {bT.replace('.0', '')} standard"), (bN, "#2471a3", f"best non-T: SpeX {bN.replace('.0', '')}")):
        t = T[n]; ok = fit & np.isfinite(t); w = 1 / C.sig[ok] ** 2
        a = (w * C.f[ok] * t[ok]).sum() / (w * t[ok] ** 2).sum()
        ax.plot(C.lam, a * t / 1000, color=col, lw=1.3, label=lab)
    ax.set_ylabel("f_nu (uJy)"); ax.legend(fontsize=7.5, loc="upper right", frameon=False)
axs[-1].set_xlabel("wavelength (nm)")
fig.suptitle(f"Roman WFI prism spectrum of {NAME} (shaded: fitted range)", fontsize=10)
plt.tight_layout()
buf = io.BytesIO(); plt.savefig(buf, dpi=110, format="png"); buf.seek(0)
im = Image.open(buf).convert("RGB"); out = f"pf/spec3/post/spec{TAG}.webp"
for q in (85, 75, 65):
    im.save(out, "WEBP", quality=q)
    if os.path.getsize(out) <= 150 * 1024: break
print(f"wrote {out} ({os.path.getsize(out) / 1024:.0f} KB, {im.size[0]}x{im.size[1]}); best T {bT}, best non-T {bN}")

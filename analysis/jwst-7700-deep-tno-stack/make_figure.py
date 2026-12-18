"""Figure: one row per candidate, three moving stacks and the stationary sky. usage: make_figure.py <proc_dir> <results.json> <out.webp>"""
import io, json, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
P, rj, out = sys.argv[1:4]; O = json.load(open(rj))["objects"]; fig, ax = plt.subplots(len(O), 4, figsize=(6.4, 1.72 * len(O)))
for r, o in enumerate(O):
    C = json.load(open(f"{P}/{o['detector']}_checks.json")); i = [c["i"] for c in C if abs(c["joint_filter"] - o["filter_joint"]) < 1e-6][0]; S = np.load(f"{P}/{o['detector']}_stamps_{i}.npy")
    sg = np.median([1.4826 * np.median(np.abs(s - np.median(s))) for s in S[:3]])
    for k, j in enumerate((0, 1, 2, 6)):
        a = ax[r, k]; s = S[j]; lo, hi = (-3 * sg, 7 * sg) if j < 3 else (np.nanmedian(s) - .01, np.nanmedian(s) + .05); a.imshow(s, origin="lower", cmap="gray", vmin=lo, vmax=hi, interpolation="nearest"); a.set_xticks([]); a.set_yticks([])
        if r == 0: a.set_title(("epoch 1", "epoch 2", "epoch 3", "stationary sky")[k], fontsize=9)
        if k < 3: a.text(1, 1, f"S/N {o['forced_sn'][k]:.1f}", color="white", fontsize=7)
    ax[r, 0].set_ylabel(f"#{o['id']}  {o['dist']:.0f} au", fontsize=9)
fig.tight_layout(pad=.4); b = io.BytesIO(); fig.savefig(b, dpi=130, format="png"); Image.open(b).convert("RGB").save(out, "WEBP", quality=82)

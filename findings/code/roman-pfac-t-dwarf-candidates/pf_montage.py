"""Contact sheets for visual vetoes (PLAN.md stage 2 item 3 a/c/d): one row per candidate, five bands (mean of all
covering visits per band, 5.6" stamps, same arcsinh stretch per row from the F158 background MAD), plus the type.
Usage: python -I pf_montage.py <stamp_dir> <prefix>_visits.csv <type.csv> <out_prefix> [rows_per_sheet]"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sdir, visf, typf, outp = sys.argv[1:5]
nper = int(sys.argv[5]) if len(sys.argv) > 5 else 10
V = pd.read_csv(visf, dtype={"visit": str})
T = pd.read_csv(typf)
T = T.sort_values(["tier", "m129"] if "tier" in T.columns else "m129").reset_index(drop=True)  # tier order when given (pf_final.py)
B = ["f087", "f106", "f129", "f158", "f184"]
for s0 in range(0, len(T), nper):
    sub = T.iloc[s0:s0 + nper]
    fig, axs = plt.subplots(len(sub), 6, figsize=(10, 1.75 * len(sub)))
    axs = np.atleast_2d(axs)
    for i, r in enumerate(sub.itertuples()):
        z = np.load(os.path.join(sdir, r.name + ".npz"))
        v = V[(V.name == r.name) & np.isfinite(V.flux)]
        ims = {}
        for b in B:
            ks = [f"{b}_{x}" for x in v[v["filter"] == b].visit if f"{b}_{x}" in z.files]
            if ks:
                st = np.nanmean([z[k] - np.nanmedian(z[k]) for k in ks], axis=0)
                ims[b] = (st, len(ks))
        ref = ims.get("f158", next(iter(ims.values())))[0]
        mad = 1.4826 * np.nanmedian(np.abs(ref - np.nanmedian(ref))) + 1e-12
        for j, b in enumerate(B):
            ax = axs[i, j]
            ax.set_xticks([]), ax.set_yticks([])
            if b in ims:
                ax.imshow(np.arcsinh(np.nan_to_num(ims[b][0]) / (2 * mad)), origin="lower", cmap="gray", vmin=-1, vmax=np.arcsinh(60))
                ax.add_patch(plt.Circle((50, 50), 8, fill=False, color="r", lw=0.5))
                ax.set_title(f"{b.upper()} x{ims[b][1]}", fontsize=7)
            else:
                ax.set_title(f"{b.upper()} none", fontsize=7)
        ax = axs[i, 5]
        ax.axis("off")
        ax.text(0, 0.5, (f"tier {r.tier}  " if hasattr(r, "tier") else "") + f"{r.name}\n{r.best} F129 {r.m129:.2f}\nd {r.d_lo:.0f}-{r.d_hi:.0f} pc", fontsize=7, va="center", family="monospace")  # range incl. A9 scale term
    fig.tight_layout()
    fig.savefig(f"{outp}_{s0 // nper + 1}.png", dpi=80)
    plt.close(fig)
print("done", (len(T) + nper - 1) // nper, "sheets")

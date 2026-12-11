"""Stage-2 review sheet per candidate: deepest-visit stamp in each band (5.6" x 5.6", north up as stored: the skycell grid
is tangent-plane, row 0 = south edge after the flip below), per-visit forced fluxes (F129/F158/F184), and the forced AB
magnitudes against the best library template (from tools/pf_type.py). One PNG per candidate + a contact sheet.

Usage: python -I pf_sheet.py <stamp_dir> <prefix>_visits.csv <type.csv> pf/library_colours.csv pf/rule.json <out_dir>
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import json
sdir, visf, typf, libf, rulef, odir = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
OFF = json.load(open(rulef))["a4_offsets"]
os.makedirs(odir, exist_ok=True)
V = pd.read_csv(visf, dtype={"visit": str})
T = pd.read_csv(typf)
L = pd.read_csv(libf)
BANDS = ["f087", "f106", "f129", "f158", "f184"]
WL = {"f087": 0.87, "f106": 1.06, "f129": 1.29, "f158": 1.58, "f184": 1.84}
files = []
def spt(rg):  # '36.0-37.0' -> 'T6-T7' (code 30 = T0, 20 = L0)
    return '-'.join('MLT'[int(float(v)) // 10 - 1] + str(int(float(v)) % 10) for v in str(rg).split('-'))


for r in T.itertuples():
    z = np.load(os.path.join(sdir, r.name + ".npz"))
    v = V[V.name == r.name]
    fig = plt.figure(figsize=(13, 5.2))
    for i, b in enumerate(BANDS):
        ax = fig.add_subplot(2, 6, i + 1)
        vb = v[(v["filter"] == b) & v.flux.notna()].sort_values("exptime", ascending=False)
        if len(vb):
            im = z[f"{b}_{vb.visit.iloc[0]}"]
            s = np.nan_to_num(im - np.nanmedian(im))
            mad = 1.4826 * np.median(np.abs(s)) + 1e-12
            ax.imshow(np.arcsinh(s / (2 * mad)), origin="lower", cmap="gray", vmin=-1, vmax=np.arcsinh(40))
            ax.add_patch(plt.Circle((50, 50), 0.2 / 0.055, fill=False, color="r", lw=0.6))
            ax.set_title(f"{b.upper()} {vb.date.iloc[0]}\nS/N {vb.snr.iloc[0]:.1f}", fontsize=8)
        ax.set_xticks([]), ax.set_yticks([])
    ax = fig.add_subplot(2, 3, 4)
    for b, c in (("f129", "tab:blue"), ("f158", "tab:green"), ("f184", "tab:red")):
        vb = v[(v["filter"] == b) & v.flux.notna()]
        t = pd.to_datetime(vb.date)
        ax.errorbar(t, vb.flux, vb.err, fmt="o", ms=3, color=c, label=b.upper())
    ax.set_ylabel("forced flux (nJy)"), ax.legend(fontsize=7), ax.tick_params(labelsize=7)
    ax.set_title("per-visit forced photometry", fontsize=8)
    ax = fig.add_subplot(2, 3, 5)
    mags, errs, wls = [], [], []
    for b in BANDS:
        vb = v[(v["filter"] == b) & v.flux.notna()]
        if not len(vb):
            continue
        w = 1 / vb.err ** 2
        f, e = (vb.flux * w).sum() / w.sum(), 1 / np.sqrt(w.sum())
        if f / e >= 3:
            ax.errorbar(WL[b], 31.4 - 2.5 * np.log10(f), 1.0857 * e / f, fmt="ko", ms=4)
        else:
            ax.plot(WL[b], 31.4 - 2.5 * np.log10(max(f, 0) + 2 * e), "kv", ms=6)
    best = L[(L["name"] == r.best_name) & (L.spt == r.best)].iloc[0]
    m129 = r.m129
    tm = {"f129": m129, "f106": m129 + best["F106-F129"] + OFF["F106-F129"], "f158": m129 - best["F129-F158"] - OFF["F129-F158"]}
    tm["f087"] = tm["f106"] + best["F087-F106"] + OFF["F087-F106"]
    tm["f184"] = tm["f158"] - best["F158-F184"] - OFF["F158-F184"]
    ax.plot([WL[b] for b in BANDS], [tm[b] for b in BANDS], "r-", lw=1, label=f"{r.best} {r.best_cls}")
    ax.invert_yaxis(), ax.set_xlabel("micron", fontsize=8), ax.set_ylabel("AB", fontsize=8), ax.legend(fontsize=7)
    ax.tick_params(labelsize=7)
    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    ax.text(0, 1, f"{r.name}\nbest {r.best} ({r.best_cls}), range {spt(r.spt_range)}\nF129 {r.m129:.2f}  d ~ {r.d_pc:.0f} pc "
                  f"({r.d_lo:.0f}-{r.d_hi:.0f})\nZ ~ {r.Z_pc:.0f} pc\n{r.f087}\nchi2 {r.chi2:.1f}", va="top", fontsize=9, family="monospace")
    fig.tight_layout()
    p = os.path.join(odir, r.name + ".png")
    fig.savefig(p, dpi=90)
    plt.close(fig)
    files.append(p)
print(len(files), "sheets in", odir)

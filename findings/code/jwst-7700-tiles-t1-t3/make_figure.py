"""Figure: one row per accepted link, three moving stacks and the stationary sky at mid-track (epoch 2).

usage: make_figure.py <known.json> <out.webp> <tile> <cal_dir> <proc_dir> [<tile> <cal_dir> <proc_dir> ...]      known.json: {"T1-1": "JPB16"}
"""
import io
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import blind_set as B  # noqa: E402

plt, C = B.plt, B.C
known = json.load(open(sys.argv[1])); rows = []
for tile, cal, proc in zip(*[sys.argv[3 + i::3] for i in range(3)]):
    C.setup(proc, cal, "")
    for i, (r, q) in enumerate(x for x in zip(json.load(open(f"{proc}/checks.json")), json.load(open(f"{proc}/dist.json"))) if x[0]["accepted"]):
        o = B.Orbit(C.G["obs"], np.array(C.G["nrca1"]["m"]["mjd"]), r["tm"], r["ra0"], r["de0"]); s = B.stacks(*o.radec(r["a"], r["b"], 1 / r["dist"])); rows.append((f"{tile}-{i + 1}", dict(r, best=q["dist"]), s))
h = (len(rows) + 1) // 2; fig, ax = plt.subplots(h, 9, figsize=(10.4, 1.3 * h + 0.2), gridspec_kw=dict(width_ratios=[1, 1, 1, 1, 0.35, 1, 1, 1, 1]))
for a in ax.ravel():
    a.set_xticks([]); a.set_yticks([])
for a in ax[:, 4]:
    a.axis("off")
for n, (name, r, s) in enumerate(rows):
    q, c = n % h, 5 * (n // h); sg = np.median([1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z))) for z in s[:3]])
    for k, j in enumerate((0, 1, 2, 4)):
        a = ax[q, c + k]; z = s[j]; m = np.nanmedian(z); lo, hi = (-3 * sg, 7 * sg) if j < 3 else (m - .01, m + .05); a.imshow(z, origin="lower", cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
        if q == 0:
            a.set_title(("epoch 1", "epoch 2", "epoch 3", "fixed sky")[k], fontsize=8)
        if k < 3:
            a.text(1, 1, f"S/N {r['forced_sn'][k]:.0f}", color="white", fontsize=6.5, bbox=dict(facecolor="black", edgecolor="none", pad=0.6))
    ax[q, c].set_ylabel(f"{name}\n{known[name] if name in known else format(r['best'], '.0f') + ' au'}", fontsize=8)
for k in range(len(rows), 2 * h):
    for a in ax[k % h, 5:]:
        a.axis("off")
fig.tight_layout(pad=.3, w_pad=.15, h_pad=.15); b = io.BytesIO(); fig.savefig(b, dpi=130, format="png"); Image.open(b).convert("RGB").save(sys.argv[2], "WEBP", quality=82)

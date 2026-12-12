"""Pixel cutouts for blind vetting (prereg V2, amendment 1 A9).

Vetting set: bright- and faint-tier survivors of V0 (w2_verdict == 'consistent') from the primary zone and the control
annulus, shuffled (seed 1085) and given anonymous ids V01, V02, ... The key (id -> zone, group) goes to
outputs/phaseD/vetting/_key.csv and is not read until every verdict is written.

For each object and filter, every covering exposure x detector (s_region polygons): the object's detector pixel from the
L2 _wcs.asdf gwcs; a 65 x 65 strip of SCI and DQ range-read from the L2 _cal.asdf (only the lz4 chunks holding those
rows); and, for persistence, the same detector pixels in the previous exposure on that detector. Output per object: a
PNG (rows: F146, F087, F062, and F146 previous-exposure; columns: exposures, then the median stack), with no position,
separation or zone shown.

Usage: uv run --no-sync python tools/cutouts.py outputs/phaseD data/groups <keys_1085_L2.tsv.gz> data/cutcache
"""
import gzip
import io
import os
import struct
import sys
from concurrent.futures import ThreadPoolExecutor

import asdf
import lz4.block
import matplotlib
import numpy as np
import pandas as pd
from matplotlib.path import Path

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
sys.path.insert(0, __file__.rsplit("vega-wide-companions", 1)[0] + "_common")
import romankit.s3 as s3  # noqa: E402
from footprints import EPOCH, tangent, vega_at  # noqa: E402
from unwise_forced import inv_tp  # noqa: E402

HALF = 32
NX = 4088
CHUNK = 1 << 22


def block_offsets(key, size):
    tail = s3.range_get(key, size - 4096, size - 1).decode("latin-1")
    i = tail.find("#ASDF BLOCK INDEX")
    return [int(l[2:]) for l in tail[i:].splitlines() if l.startswith("- ")]


def read_rows(key, off, itemsize, dtype, y0, y1):
    """rows y0..y1-1 of a 4088-wide lz4 ASDF block starting at file offset off"""
    hdr = s3.range_get(key, off, off + 6 + 48 - 1)
    hsize = struct.unpack(">H", hdr[4:6])[0]
    flags, comp, alloc, used, dsize = struct.unpack(">I4sQQQ", hdr[6:38])
    start = off + 6 + hsize
    b0, b1 = y0 * NX * itemsize, y1 * NX * itemsize
    k0, k1 = b0 // CHUNK, (b1 - 1) // CHUNK
    pos, k, raw = start, 0, b""
    while k <= k1:
        L = struct.unpack(">I", s3.range_get(key, pos, pos + 3))[0]
        if k >= k0:
            raw += lz4.block.decompress(s3.range_get(key, pos + 4, pos + 4 + L - 1))
        pos += 4 + L
        k += 1
    a = np.frombuffer(raw, dtype=dtype)
    first = k0 * CHUNK // itemsize
    return a[(y0 * NX - first):(y1 * NX - first)].reshape(y1 - y0, NX)


def wcs_for(key, cache):
    p = os.path.join(cache, os.path.basename(key))
    if not os.path.exists(p):
        s3.download(key, p)
    with asdf.open(p, lazy_load=False, memmap=False) as af:
        tree = af.tree.get("roman", af.tree)
        return tree["wcs_l2"]


def cutout(visit, exp, det, filt, ra, dec, sizes, cache, px=None):
    base = f"roman/public/1085/L2/{visit}_{exp:04d}_{det}_{filt}"
    if px is None:
        w = wcs_for(base + "_wcs.asdf", cache)
        x, y = w.invert(ra, dec)
        px = (float(x), float(y))
    x, y = int(round(px[0])), int(round(px[1]))
    y0, y1 = max(0, y - HALF), min(NX, y + HALF + 1)
    key = base + "_cal.asdf"
    offs = block_offsets(key, sizes[key])
    sci = read_rows(key, offs[9], 4, "<f4", y0, y1)[:, max(0, x - HALF):x + HALF + 1]
    dq = read_rows(key, offs[10], 4, "<u4", y0, y1)[:, max(0, x - HALF):x + HALF + 1]
    return px, sci, dq


def show(ax, im, title):
    if im is None or im.size == 0:
        ax.axis("off")
        return
    med = np.nanmedian(im)
    mad = 1.4826 * np.nanmedian(np.abs(im - med)) + 1e-6
    ax.imshow(np.arcsinh((im - med) / (3 * mad)), origin="lower", cmap="gray", vmin=-1, vmax=4)
    ax.plot([HALF], [HALF], marker="+", color="none")
    ax.add_patch(plt.Circle((HALF, HALF), 6, fill=False, color="r", lw=0.5))
    ax.set_title(title, fontsize=5)
    ax.set_xticks([])
    ax.set_yticks([])


def main():
    out, gdir, keys_tsv, cache = sys.argv[1:5]
    vdir = os.path.join(out, "vetting")
    os.makedirs(vdir, exist_ok=True)
    os.makedirs(cache, exist_ok=True)
    sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in gzip.open(keys_tsv, "rt")}
    sets = []
    for zone in ("primary", "control"):
        S = pd.read_csv(os.path.join(out, f"unwise_survivors_{zone}.csv"))
        S = S[(S.list != "secondary") & (S.w2_verdict == "consistent")].copy()
        S["zone"] = zone
        sets.append(S)
    V = pd.concat(sets).sample(frac=1, random_state=1085).reset_index(drop=True)
    V["vid"] = [f"V{i + 1:02d}" for i in range(len(V))]
    V[["vid", "zone", "g", "x", "y", "mag", "r_arcmin"]].to_csv(os.path.join(vdir, "_key.csv"), index=False)
    vra, vdec = vega_at(EPOCH)
    allf = pd.read_csv(os.path.join("outputs", "phaseA", "footprints.csv"))
    allf = allf.sort_values("start")
    for _, o in V.iterrows():
        ra, dec = inv_tp(np.array([o.x]), np.array([o.y]), vra, vdec)
        ra, dec = float(ra[0]), float(dec[0])
        panels = {}
        for flt in ("f146", "f087", "f062"):
            foot = pd.read_csv(os.path.join(gdir, f"foot_{flt}.csv"))
            jobs = []
            for _, r in foot.iterrows():
                v = [float(s) for s in r.s_region.split()]
                poly = np.array([tangent(v[k], v[k + 1], vra, vdec) for k in range(0, len(v), 2)]) * 3600
                if Path(poly).contains_point((o.x, o.y)):
                    jobs.append((r.visit, int(r.exp), r.det))
            with ThreadPoolExecutor(8) as ex:
                res = list(ex.map(lambda j: (j, cutout(*j, flt, ra, dec, sizes, cache)), jobs))
            panels[flt] = res
        prev = []
        for (visit, exp, det), (px, _, _) in panels["f146"]:
            same = allf[(allf.det == det)]
            t0 = allf[(allf.visit == visit) & (allf.exp == exp) & (allf.det == det)].start.iloc[0]
            earlier = same[same.start < t0]
            if len(earlier):
                p = earlier.iloc[-1]
                prev.append(((p.visit, int(p.exp), det, p.filt), cutout(p.visit, int(p.exp), det, p.filt, ra, dec,
                                                                        sizes, cache, px=px)))
        ncol = max(len(panels[f]) for f in panels) + 1
        fig, axes = plt.subplots(4, ncol, figsize=(ncol * 0.9, 4 * 1.0), dpi=150)
        for row, flt in enumerate(("f146", "f087", "f062")):
            ims = []
            for c, (j, (px, sci, dq)) in enumerate(panels[flt]):
                im = np.where(dq & 1, np.nan, sci)
                if im.shape == (2 * HALF + 1, 2 * HALF + 1):
                    ims.append(im)
                show(axes[row, c], im, f"{flt} {c + 1} dq{int(np.bitwise_or.reduce(dq[HALF - 3:HALF + 4, HALF - 3:HALF + 4].ravel()))}")
            for c in range(len(panels[flt]), ncol - 1):
                axes[row, c].axis("off")
            show(axes[row, ncol - 1], np.nanmedian(ims, axis=0) if ims else None, f"{flt} median")
        for c in range(ncol):
            axes[3, c].axis("off")
        for c, (j, (_, sci, dq)) in enumerate(prev[:ncol]):
            show(axes[3, c], sci, f"prev {j[3]}")
        fig.suptitle(f"{o.vid}", fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(vdir, f"{o.vid}.png"))
        plt.close(fig)
        print(o.vid, {f: len(panels[f]) for f in panels}, "prev", len(prev))


if __name__ == "__main__":
    main()

"""Stage B1 (pre-registered): image cutouts from the L3 coadds of both passes, F062/F129/F184, 6 arcsec, plus a 30 arcsec
F129 and F184 context panel from the reference visit (for spikes, ghosts and neighbours). Reads only the needed lz4 chunks of
each coadd's `data` array with HTTP range requests (no whole-file downloads). Pixel positions come from the candidate's
x_psf, y_psf in the reference F129 catalogue (all coadds of a skycell share one pixel grid).

Automated numbers per image: peak and local S/N in a 0.3 arcsec radius, distance (coadd pixels) to the nearest pixel with no
data (NaN) within the cutout. Visual judgements are recorded separately (b1_judgements.csv).

Usage: python -I b1_cutouts.py <fetch tools dir> <cats dir>/<pid> <sel dir> <out dir>
"""
import json
import re
import struct
import sys
from pathlib import Path

import lz4.block
import matplotlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BASE = "https://stpubdata.s3.amazonaws.com/roman/public/{pid}/L3/r0{pid}_p_v{visit}_{cell}_{filt}_coadd.asdf"
PIX = 0.055  # arcsec per coadd pixel (pixel_scale_ref in the coadd metadata)
HALF6, HALF30 = 55, 273


class Coadd:
    def __init__(self, fetch, url):
        self.f, self.url = fetch, url
        head = b""
        while True:
            head += fetch.get(url, headers={"Range": f"bytes={len(head)}-{len(head) + 199999}"})
            m = re.search(rb"\r?\n\.\.\.\r?\n", head)
            if m:
                break
        y = head[:m.start()].decode("utf-8", "replace").splitlines()
        src = None
        for i, l in enumerate(y):
            if re.match(r"^  data: !core/ndarray", l):
                src = int(re.search(r"source: (\d+)", "\n".join(y[i:i + 3])).group(1))
                self.shape = [int(v) for v in re.search(r"shape: \[(\d+), (\d+)\]", "\n".join(y[i:i + 6])).groups()]
                break
        tail = fetch.get(url, headers={"Range": "bytes=-65536"})
        k = tail.find(b"#ASDF BLOCK INDEX")
        idx = [int(x[2:]) for x in tail[k:].decode().splitlines() if x.startswith("- ")]
        off = idx[src]
        h = fetch.get(url, headers={"Range": f"bytes={off}-{off + 63}"})
        hs = struct.unpack(">H", h[4:6])[0]
        _, comp, _, used, size = struct.unpack(">I4sQQQ", h[6:38])
        assert comp == b"lz4\x00", comp
        self.start, self.used, self.size = off + 6 + hs, used, size
        self.chunks = []  # (file offset of chunk header, compressed length, first float index)

    def rows(self, y0, y1):
        ny, nx = self.shape
        y0, y1 = max(y0, 0), min(y1, ny)
        want0, want1 = y0 * nx * 4, y1 * nx * 4
        pos, ubyte, out = self.start, 0, []
        known = {c[0]: c for c in self.chunks}
        while pos < self.start + self.used and ubyte < want1:
            if pos in known:
                _, L, usz = known[pos]
            else:
                hdr = self.f.get(self.url, headers={"Range": f"bytes={pos}-{pos + 7}"})
                L = struct.unpack(">I", hdr[:4])[0]
                usz = struct.unpack("<I", hdr[4:8])[0]
                self.chunks.append((pos, L, usz))
            if ubyte + usz > want0:
                raw = self.f.get(self.url, headers={"Range": f"bytes={pos + 4}-{pos + 4 + L - 1}"})
                out.append((ubyte, lz4.block.decompress(raw)))
            ubyte += usz
            pos += 4 + L
        buf = b"".join(b for _, b in out)
        b0 = out[0][0]
        arr = np.frombuffer(buf[want0 - b0: want1 - b0], dtype="<f4").reshape(y1 - y0, nx)
        return arr, y0


def stamp(c, x, y, half):
    arr, y0 = c.rows(int(round(y)) - half, int(round(y)) + half + 1)
    xi = int(round(x))
    x0 = max(xi - half, 0)
    return arr[:, x0: xi + half + 1].astype(float), x - x0, y - y0


def stats(img, x, y):
    yy, xx = np.indices(img.shape)
    r = np.hypot(xx - x, yy - y) * PIX
    good = np.isfinite(img)
    bg = img[good & (r > 1.5)]
    med, mad = (np.median(bg), 1.4826 * np.median(np.abs(bg - np.median(bg)))) if bg.size > 50 else (np.nan, np.nan)
    core = good & (r <= 0.3)
    peak = float(np.nanmax(img[core])) if core.any() else np.nan
    nan_d = float(np.min(np.hypot(xx[~good] - x, yy[~good] - y))) if (~good).any() else 999.0
    return {"peak_sn": (peak - med) / mad if mad > 0 else np.nan, "nan_dist_pix": round(nan_d, 1)}


def main():
    sys.path.insert(0, sys.argv[1])
    import fetch
    cdir, sel, out = Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    pid = cdir.name
    s = pd.read_csv(sel / "stageA.csv")
    P = pd.read_csv(sel / "passes.csv", dtype=str).set_index("cell")
    cache, rows = {}, []
    for i, r in s.iterrows():
        pr = P.loc[r.cell]
        cat = pq.read_table(cdir / r.cell / f"{pr.ref_f129}_f129.parquet").to_pandas()
        d = np.hypot((cat.ra_psf - r.ra_A) * np.cos(np.radians(r.dec_A)), cat.dec_psf - r.dec_A) * 3600
        j = int(np.nanargmin(d.values))
        x, y = float(cat.x_psf.iloc[j]), float(cat.y_psf.iloc[j])
        panels = []
        for pas, pre in (("A", "ref"), ("B", "sec")):
            for filt in ("f062", "f129", "f184"):
                v = pr.get(f"{pre}_{filt}")
                if not isinstance(v, str):
                    panels.append((f"{filt} {pas}", None, None, None)); continue
                key = (r.cell, v, filt)
                if key not in cache:
                    cache[key] = Coadd(fetch, BASE.format(pid=pid, visit=v, cell=r.cell, filt=filt))
                img, xs, ys = stamp(cache[key], x, y, HALF6)
                st = stats(img, xs, ys)
                rows.append({"idx": i, "tier": r.tier, "cell": r.cell, "pass": pas, "filter": filt, "visit": v,
                             "x": round(x, 1), "y": round(y, 1), **st})
                panels.append((f"{filt} {pas}", img, xs, ys))
        for filt in ("f129", "f184"):
            img, xs, ys = stamp(cache[(r.cell, pr[f"ref_{filt}"], filt)], x, y, HALF30)
            panels.append((f"{filt} A 30\"", img, xs, ys))
        fig, ax = plt.subplots(2, 4, figsize=(13, 6.6))
        for a, (name, img, xs, ys) in zip(ax.ravel(), panels[:3] + panels[6:7] + panels[3:6] + panels[7:8]):
            a.set_xticks([]); a.set_yticks([]); a.set_title(name, fontsize=9)
            if img is None:
                a.text(0.5, 0.5, "no data", ha="center", transform=a.transAxes); continue
            fin = img[np.isfinite(img)]
            lo, hi = np.percentile(fin, [5, 99.5]) if fin.size else (0, 1)
            a.imshow(np.arcsinh((img - lo) / max(hi - lo, 1e-9) * 10), origin="lower", cmap="gray_r")
            rad = 0.5 / PIX if "30" not in name else 3 / PIX
            a.add_patch(plt.Circle((xs, ys), rad, fill=False, color="r", lw=0.8))
        fig.suptitle(f"#{i} tier {r.tier} {r.cell} RA {r.ra_A:.5f} Dec {r.dec_A:.5f} F129 {r.m129_A:.2f} c {r.c_A:.2f}/{r.c_B:.2f}",
                     fontsize=10)
        fig.tight_layout()
        fig.savefig(out / f"b1_{i:02d}.png", dpi=80)
        plt.close(fig)
        print(i, r.cell, "done", flush=True)
    pd.DataFrame(rows).round(2).to_csv(out / "b1_auto.csv", index=False)
    (out / "b1_files.json").write_text(json.dumps(sorted("|".join(k) for k in cache), indent=0))


if __name__ == "__main__":
    main()

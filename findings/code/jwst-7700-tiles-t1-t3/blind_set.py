"""Blind image set over one or more tiles: real links, injected look-alikes (PSFs trailed over the exposure, added at displaced copies of the real paths) and
blank displaced paths, shuffled. The key is written apart from the images.

usage: blind_set.py <out_dir> <key.json> <seed> <cal_dir> <proc_dir> [<cal_dir> <proc_dir> ...]
"""
import json
import sys
import warnings
from pathlib import Path

import matplotlib
import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_tile as C  # noqa: E402
from orbit import DET, Orbit  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

warnings.filterwarnings("ignore"); ks = np.arange(-15, 16)


def crop(a, y0, x0, n):
    """n x n cut-out with NaN outside the array (sources near a detector edge)."""
    o = np.full((n, n), np.nan); ya, yb, xa, xb = max(y0, 0), min(y0 + n, a.shape[0]), max(x0, 0), min(x0 + n, a.shape[1])
    if yb > ya and xb > xa:
        o[ya - y0:yb - y0, xa - x0:xb - x0] = a[ya:yb, xa:xb]
    return o


def stacks(ra, de, mag=None):
    """Three moving stacks and the static sky at the three mid-epoch positions; None if an epoch has under 5 exposures at the centre."""
    mov, sky = [], []; P = {d: C.path(d, ra, de) for d in DET}
    for j in range(3):
        im, we, best = np.zeros((31, 31)), np.zeros((31, 31)), (0, None)
        for d in DET:
            if P[d] is None:
                continue
            x, y, tx, ty = P[d]; g = C.G[d]; n = 0; H, W = g["D"].shape[1:]
            for k in range(16 * j, 16 * j + 16):
                if not (np.isfinite(x[k]) and -5 < x[k] < W + 4 and -5 < y[k] < H + 4):
                    continue
                y0, x0 = int(y[k]) - 18, int(x[k]) - 18; c = crop(g["D"][k], y0, x0, 38)
                if mag:
                    gy, gx = np.mgrid[y0:y0 + 38, x0:x0 + 38]; c = c + 10 ** (-0.4 * (mag[j] - g["m"]["zp"])) * np.mean([C.psf(g["e"], gx - x[k] - s * tx[k], gy - y[k] - s * ty[k]) for s in C.STEPS[::2]], axis=0)
                ok = np.isfinite(c); yy, xx = np.meshgrid(y[k] + ks - y0, x[k] + ks - x0, indexing="ij"); v = ndi.map_coordinates(np.where(ok, c, 0), [yy, xx], order=1); o = ndi.map_coordinates(ok.astype(float), [yy, xx], order=1) > 0.9
                im += np.where(o, v, 0); we += o; n += bool(o[15, 15])
            k = 16 * j + 8
            if n > best[0] and np.isfinite(x[k]):
                best = (n, crop(g["s"], int(y[k]) - 15, int(x[k]) - 15, 31))
        if we[15, 15] < 5 or best[1] is None:
            return None
        mov.append(np.where(we > 2, im / np.maximum(we, 1), np.nan)); sky.append(best[1])
    return mov + sky


def main():
    outd, keyf, seed = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]); outd.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(seed); items = []
    for cal, proc in zip(sys.argv[4::2], sys.argv[5::2]):
        C.setup(proc, cal, "")
        for i, r in enumerate(x for x in json.load(open(f"{proc}/checks.json")) if x["accepted"]):
            o = Orbit(C.G["obs"], np.array(C.G["nrca1"]["m"]["mjd"]), r["tm"], r["ra0"], r["de0"]); ra, de = o.radec(r["a"], r["b"], 1 / r["dist"]); s = stacks(ra, de)
            items.append(["real", f"{proc}#{i}", s]); assert s is not None
            for kind in ("injected", "injected", "blank", "blank"):
                for _ in range(500):
                    an, rr = rng.uniform(0, 2 * np.pi), rng.uniform(4, 25) / 3600; m = [q + rng.uniform(-0.15, 0.15) for q in r["mag_psf"]] if kind == "injected" else None
                    s = stacks(ra + rr * np.cos(an), de + rr * np.sin(an), m)
                    if s:
                        break
                assert s; items.append([kind, proc, s])
    key = {}
    for q, i in enumerate(rng.permutation(len(items))):
        kind, name, s = items[i]; key[f"{q + 1:02d}"] = [kind, name]; fig, ax = plt.subplots(2, 3, figsize=(7.5, 5.2)); sg = np.median([1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z))) for z in s[:3]])
        for j in range(3):
            ax[0, j].imshow(s[j], origin="lower", cmap="gray", vmin=-3 * sg, vmax=6 * sg, interpolation="nearest"); ax[0, j].set_title(f"moving stack, epoch {j + 1}", fontsize=8); z = s[3 + j]; q0 = np.nanmedian(z)
            ax[1, j].imshow(z, origin="lower", cmap="gray", vmin=q0 - .01, vmax=q0 + .05, interpolation="nearest"); ax[1, j].set_title(f"fixed sky, epoch {j + 1} position", fontsize=8)
        for b in ax.ravel():
            b.set_xticks([0, 15, 30]); b.set_yticks([0, 15, 30]); b.tick_params(labelsize=6)
        fig.suptitle(f"Item {q + 1:02d}", fontsize=9); fig.tight_layout(); fig.savefig(outd / f"item_{q + 1:02d}.png", dpi=90); plt.close(fig)
    keyf.parent.mkdir(parents=True, exist_ok=True); keyf.write_text(json.dumps(key, indent=1)); print("items", len(items))


if __name__ == "__main__":
    main()

"""Phase B5: position angles of Vega's diffraction spikes on the sky, from the density of all detections (no colours).

All program 1085 exposures share one roll (pa_v3 about 205 deg), so the spikes fall on the same sky position angles in
every exposure. Detections from the near-zone catalogues (all filters) at 1-10 arcmin are binned in position angle
(east of north, 0.5 deg bins), separately for 1-3, 3-5, 5-10 arcmin. Spike PAs are the bins whose count exceeds the
median by > 5 sigma (Poisson). The mask half-width is set from the measured profile width (FWHM of the stacked
peak), recorded in spikes.txt.

Usage: uv run --no-sync python tools/spikes.py outputs/phaseA/footprints.csv data/cats outputs/phaseB
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402


def main():
    fp, cdir, outdir = sys.argv[1:4]
    vra, vdec = vega_at(EPOCH)
    man = pd.read_csv(os.path.join(cdir, "_manifest.csv"))
    xs, ys = [], []
    for n in man[man.set == "near"].name:
        t = pq.read_table(os.path.join(cdir, n), columns=["ra", "dec"]).to_pandas()
        x, y = tp(t.ra.values, t.dec.values, vra, vdec)
        xs.append(x)
        ys.append(y)
    x, y = np.concatenate(xs), np.concatenate(ys)
    r = np.hypot(x, y) / 60
    pa = np.degrees(np.arctan2(x, y)) % 360  # east of north (x = east)
    bins = np.arange(0, 360.01, 0.5)
    out = []
    for a, b in ((1, 3), (3, 5), (5, 10)):
        h, _ = np.histogram(pa[(r >= a) & (r < b)], bins)
        med = np.median(h)
        z = (h - med) / np.sqrt(max(med, 1))
        peaks = bins[:-1][z > 5] + 0.25
        print(f"{a}-{b}': median {med:.0f} per 0.5 deg; bins > 5 sigma: {len(peaks)}")
        print("   ", np.round(peaks, 2).tolist())
        for p, zz, hh in zip(bins[:-1] + 0.25, z, h):
            out.append(dict(r_in=a, r_out=b, pa=p, n=hh, z=round(zz, 2)))
    pd.DataFrame(out).to_csv(os.path.join(outdir, "spike_pa_hist.csv"), index=False)


if __name__ == "__main__":
    main()

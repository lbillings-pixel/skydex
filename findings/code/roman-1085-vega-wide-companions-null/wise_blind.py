"""Phase B2: how far Vega's glare blinds CatWISE2020.

CatWISE2020 (Marocco et al. 2021; IRSA table catwise_2020) within 0.85 deg of Vega (epoch 2026.93 position; the
~8 arcsec offset from the CatWISE epoch does not matter at the radii used). Per separation annulus: source density
(all, and W2 SNR >= 5 with W2 < 16 and < 16.5), as a ratio to the 40-51 arcmin reference annulus, plus the W2 magnitude where
the counts peak (a completeness proxy) and the fraction of sources with any artefact flag (cc_flags != 0000).
Control: a field 2.2 deg east at the same Dec (count only, from the query log).

Usage: uv run --no-sync python tools/wise_blind.py data/catwise/catwise_vega_085.csv outputs/phaseB/wise_blind.csv
"""
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402


def main():
    src, out = sys.argv[1], sys.argv[2]
    d = pd.read_csv(src, dtype={"cc_flags": str, "ab_flags": str})
    vra, vdec = vega_at(EPOCH)
    dx = (d.ra - vra) * np.cos(np.radians(vdec))
    d["r_arcmin"] = np.hypot(dx, d.dec - vdec) * 60
    edges = [0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12.5, 15, 20, 25, 30, 40, 51]
    ref = d[(d.r_arcmin >= 40) & (d.r_arcmin < 51)]
    ref_area = np.pi * (51 ** 2 - 40 ** 2)
    good = lambda x, lim: x[(x.w2snr >= 5) & (x.w2mpro < lim)]  # noqa: E731
    rows = []
    for a, b in zip(edges, edges[1:]):
        x = d[(d.r_arcmin >= a) & (d.r_arcmin < b)]
        area = np.pi * (b ** 2 - a ** 2)
        h, e = np.histogram(x.w2mpro.dropna(), bins=np.arange(8, 19.01, 0.25))
        peak = e[np.argmax(h)] + 0.125 if h.sum() > 20 else np.nan
        rows.append(dict(
            r_in=a, r_out=b, n_all=len(x),
            dens_ratio_all=round(len(x) / area / (len(ref) / ref_area), 3),
            dens_ratio_w2lt16=round(len(good(x, 16)) / area / (len(good(ref, 16)) / ref_area), 3),
            dens_ratio_w2lt16p5=round(len(good(x, 16.5)) / area / (len(good(ref, 16.5)) / ref_area), 3),
            w2_count_peak=peak, frac_cc_flagged=round((x.cc_flags.fillna("0000") != "0000").mean(), 3) if len(x) else np.nan))
    t = pd.DataFrame(rows)
    t.to_csv(out, index=False)
    print(f"sources: {len(d)}; reference annulus 40-51': {len(ref)} "
          f"({len(ref) / ref_area:.2f} per arcmin2); W2<16 SNR>=5: {len(good(ref, 16)) / ref_area:.3f} per arcmin2")
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()

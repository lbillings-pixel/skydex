"""Phase A: exposure coverage of program 1085 against separation from Vega.

Samples a 3-arcsec grid in the tangent plane at Vega (epoch 2026.93) and counts, per filter, how many exposures cover
each point (detector polygons from footprints.csv; chip gaps fall out naturally). Reports per separation annulus:
the area with >= 1, >= 6, >= 12 exposures, and the median count. Also counts coverage when exposures in which the point
lies on the same detector as Vega are excluded (that detector holds the saturated core, its bleed and its halo).

Usage: uv run --no-sync python tools/coverage.py outputs/phaseA/footprints.csv outputs/phaseA/coverage.csv
"""
import csv
import math
import sys
from collections import defaultdict

import numpy as np
from matplotlib.path import Path

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, tangent, vega_at  # noqa: E402

AU_PER_DEG = 3600 * 1000 / 130.23  # 1 arcsec = 1000/plx au


def main():
    fp, out = sys.argv[1], sys.argv[2]
    vra, vdec = vega_at(EPOCH)
    rows = list(csv.DictReader(open(fp)))
    step = 3.0 / 3600
    g = np.arange(-0.85, 0.85 + step, step)
    X, Y = np.meshgrid(g, g)
    pts = np.c_[X.ravel(), Y.ravel()]
    R = np.hypot(pts[:, 0], pts[:, 1])
    cnt = defaultdict(lambda: np.zeros(len(pts), int))
    cnt_x = defaultdict(lambda: np.zeros(len(pts), int))
    for r in rows:
        v = [float(x) for x in r["s_region"].split()]
        poly = [tangent(v[i], v[i + 1], vra, vdec) for i in range(0, len(v), 2)]
        m = Path(poly).contains_points(pts)
        cnt[r["filt"]] += m
        if r["vega_on_det"] == "0":
            cnt_x[r["filt"]] += m
    edges = [0, 1 / 60, 2 / 60, 5 / 60, 10 / 60, 0.25, 0.375, 0.5, 0.65, 0.85]
    cell = (step ** 2)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["r_in_arcmin", "r_out_arcmin", "au_in", "au_out", "filter", "area_deg2_ge1", "area_deg2_ge6",
                    "area_deg2_ge12", "median_n", "area_deg2_ge6_excl_vega_det", "median_n_excl_vega_det"])
        for a, b in zip(edges, edges[1:]):
            sel = (R >= a) & (R < b)
            for flt in sorted(cnt):
                c, cx = cnt[flt][sel], cnt_x[flt][sel]
                w.writerow([round(a * 60, 1), round(b * 60, 1), round(a * AU_PER_DEG), round(b * AU_PER_DEG), flt,
                            round((c >= 1).sum() * cell, 4), round((c >= 6).sum() * cell, 4),
                            round((c >= 12).sum() * cell, 4), int(np.median(c)),
                            round((cx >= 6).sum() * cell, 4), int(np.median(cx))])
    for flt in sorted(cnt):
        c = cnt[flt]
        print(flt, "area >=1:", round((c >= 1).sum() * cell, 3), "deg2; >=6:", round((c >= 6).sum() * cell, 3),
              "; >=12:", round((c >= 12).sum() * cell, 3), "; max", c.max())


if __name__ == "__main__":
    main()

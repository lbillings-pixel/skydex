"""Webb F150W pipeline catalogues as compact arrays, positions moved to the PHATTER frame. usage: webbcat.py <data dir> <proc dir>"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos

KEEP = ("label", "xcentroid", "ycentroid", "sky_centroid.ra", "sky_centroid.dec", "aper30_flux", "aper50_flux", "aper70_flux", "aper_total_flux", "sharpness", "roundness", "nn_dist", "is_extended", "CI_70_30")


def main(data, proc):
    for tile in mos.TILES:
        f = [p for p in Path(data, "jwst").glob("*f150w_cat.ecsv") if f"-{tile}_" in p.name][0]; rows = []
        with open(f, encoding="utf-8") as h:
            for line in h:
                if not line.startswith("#"):
                    head = next(csv.reader([line], delimiter=" ")); break
            ix = [head.index(k) for k in KEEP]
            for r in csv.reader(h, delimiter=" "):
                rows.append([1.0 if r[i] == "True" else 0.0 if r[i] == "False" else float(r[i]) if r[i] else np.nan for i in ix])
        a = np.array(rows); m = mos.Mosaic(data, tile, "f150w"); m.grid = json.load(open(f"{proc}/grid_f150w_{tile}.json")); ra, de = m.sky(a[:, 1], a[:, 2]); S, fx, fy = None, None, None
        P = np.concatenate([mos.photometry(*m.stamps(a[i:i + 20000, 1], a[i:i + 20000, 2]), m.scale) for i in range(0, len(a), 20000)])
        with np.errstate(all="ignore"):
            mag = 8.90 - 2.5 * np.log10(P[:, 0] * m.jy)
        np.savez(f"{proc}/webb_f150w_{tile}.npz", ra=ra, dec=de, mag=mag, P=P, cat=a, names=np.array(KEEP)); print(tile, "sources", len(a), "offset between header and catalogue positions (mas)", round(float(np.median(np.hypot((ra - a[:, 3]) * 0.86, de - a[:, 4])) * 3.6e6), 1), "with own AB magnitude", int(np.isfinite(mag).sum()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

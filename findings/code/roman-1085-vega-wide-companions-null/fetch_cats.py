"""Phase B4: download the pipeline L4 catalogues (columns only) for the zone near Vega and for a reference far field.

Near: every exposure x detector whose footprint comes within R_NEAR arcmin of Vega.
Reference: exposure x detector footprints entirely beyond R_REF_MIN arcmin (random 60 per filter, seed 1085).
Only the columns needed for positions, fluxes and flags are kept, written to data/cats/<name>.parquet.

Usage: uv run --no-sync python tools/fetch_cats.py outputs/phaseA/footprints.csv data/cats
"""
import os
import random
import sys
from concurrent.futures import ThreadPoolExecutor

import fsspec
import pandas as pd
import pyarrow.parquet as pq

BASE = "https://stpubdata.s3.amazonaws.com/roman/public/1085/L4/"
R_NEAR, R_REF_MIN = 15.0, 27.0
COLS = ["label", "ra", "dec", "ra_psf", "dec_psf", "x_psf", "y_psf", "x_centroid", "y_centroid", "psf_flux",
        "psf_flux_err", "aper04_flux", "aper04_flux_err", "kron_flux", "is_extended", "psf_flags", "psf_gof",
        "warning_flags", "image_flags", "image_flags2", "det_significance", "fwhm", "sharpness", "roundness1",
        "segment_area", "nn_distance"]


def get(name, outdir):
    dst = os.path.join(outdir, name)
    if os.path.exists(dst):
        return name, "cached"
    with fsspec.open(BASE + name, "rb", block_size=4 * 2**20) as f:
        t = pq.read_table(f, columns=COLS)
    pq.write_table(t, dst + ".tmp")
    os.replace(dst + ".tmp", dst)
    return name, t.num_rows


def main():
    fp, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    f = pd.read_csv(fp)
    f["name"] = f.visit + "_" + f.exp.astype(str).str.zfill(4) + "_" + f.det + "_" + f.filt + "_cat.parquet"
    near = f[f.sep_min_deg < R_NEAR / 60]
    random.seed(1085)
    ref = []
    for flt, g in f[f.sep_min_deg > R_REF_MIN / 60].groupby("filt"):
        ref += random.sample(list(g.name), min(60, len(g)))
    names = sorted(set(near.name) | set(ref))
    pd.DataFrame({"name": names, "set": ["near" if n in set(near.name) else "ref" for n in names]}).to_csv(
        os.path.join(outdir, "_manifest.csv"), index=False)
    with ThreadPoolExecutor(12) as ex:
        res = list(ex.map(lambda n: get(n, outdir), names))
    print(f"near {len(near)}, ref {len(ref)}, total {len(names)}; fetched rows {sum(r for _, r in res if r != 'cached')}")


if __name__ == "__main__":
    main()

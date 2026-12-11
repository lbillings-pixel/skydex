"""Fetch a column subset of the PFAC (1084) per-visit skycell catalogues (HTTP range reads) for every skycell that has an
F129 catalogue; one parquet per skycell in <outdir>, rows tagged with visit, filter, time_mean, exposure_time.
Resumable: skycells already written are skipped.

Usage: python -I pf_fetch.py pf/footers.csv pf/cat [nthreads] [required filters, default f129; e.g. f087,f106,f129,f158,f184]
"""
import os, sys, time, concurrent.futures as cf
import numpy as np, pandas as pd, pyarrow.parquet as pq, fsspec

foot, outdir = sys.argv[1], sys.argv[2]
nth = int(sys.argv[3]) if len(sys.argv) > 3 else 16
need = sys.argv[4].split(",") if len(sys.argv) > 4 else ["f129"]  # skycell must have catalogues in all these filters
COLS = ["label", "ra", "dec", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "x_psf", "y_psf", "x_centroid", "y_centroid",
        "psf_flux", "psf_flux_err", "aper02_flux", "aper02_flux_err", "aper04_flux", "aper04_flux_err", "aper08_flux",
        "aper08_flux_err", "kron_flux", "kron_flux_err", "segment_flux", "is_extended", "sharpness", "roundness1",
        "fluxfrac_radius_50", "fwhm", "ellipticity", "segment_area", "nn_distance", "det_significance", "warning_flags",
        "image_flags", "psf_flags", "psf_gof"]
OPTIONAL = {"det_significance"}  # absent from romancal 1.0.x catalogues; not used downstream (NaN when absent)
F = pd.read_csv(foot)
cells = sorted(set.intersection(*[set(F.loc[F["filter"] == f, "skycell"]) for f in need]))
F = F[F.skycell.isin(cells)]
os.makedirs(outdir, exist_ok=True)
todo = [c for c in cells if not os.path.exists(os.path.join(outdir, c + ".parquet"))]
print(f"{len(cells)} skycells with F129, {len(F)} catalogues; {len(todo)} skycells to fetch", flush=True)
fs = fsspec.filesystem("https")


def get(r):
    for attempt in range(4):
        try:
            with fs.open("https://stpubdata.s3.amazonaws.com/" + r.key, "rb", block_size=512 * 1024, cache_type="readahead") as f:
                pf_ = pq.ParquetFile(f, pre_buffer=True)
                have = set(pf_.schema_arrow.names)
                miss = [c for c in COLS if c not in have and c not in OPTIONAL]
                if miss:  # empty catalogue (only flagged_spatial_id): no rows
                    if pf_.metadata.num_rows:
                        raise IOError(f"missing columns {miss} with {pf_.metadata.num_rows} rows")
                    t = pd.DataFrame(columns=COLS)
                else:
                    t = pf_.read(columns=[c for c in COLS if c in have]).to_pandas()
                    for c in COLS:
                        if c not in t:
                            t[c] = np.nan
                    t = t[COLS]
            t["visit"], t["filter"], t["time_mean"], t["exptime"] = r.visit, r.filter, r.time_mean, r.exposure_time
            return t
        except Exception as e:
            err = e
            time.sleep(2 + 3 * attempt)
    print("FAILED", r.key, err, flush=True)
    return None


t0 = time.time()
with cf.ThreadPoolExecutor(nth) as ex:
    for i, c in enumerate(todo, 1):
        rows = list(F[F.skycell == c].itertuples())
        parts = list(ex.map(get, rows))
        if any(p is None for p in parts):
            print("skycell", c, "incomplete; not written", flush=True)
            continue
        D = pd.concat(parts, ignore_index=True)
        D.to_parquet(os.path.join(outdir, c + ".parquet.part"), index=False)
        os.replace(os.path.join(outdir, c + ".parquet.part"), os.path.join(outdir, c + ".parquet"))
        if i % 10 == 0:
            print(f"{i}/{len(todo)} skycells, {time.time() - t0:.0f}s", flush=True)
print(f"done in {time.time() - t0:.0f}s", flush=True)

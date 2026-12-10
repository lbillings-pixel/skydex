"""Fetch a column subset of Roman L4 per-exposure catalogues for one program's imaging exposures (HTTP range reads),
tag rows with exposure metadata, and write one parquet.
Usage: python -I eu_rcat.py <pid e.g. 1042> <inv/exposures.tsv> <inv/keys_<pid>_L4.tsv.gz> <out.parquet> [nthreads]"""
import sys, gzip, time, concurrent.futures as cf
import pandas as pd, pyarrow as pa, pyarrow.parquet as pq, fsspec

pid, expf, keyf, out = sys.argv[1:5]; nth = int(sys.argv[5]) if len(sys.argv) > 5 else 12
COLS = ["label", "x_psf", "y_psf", "x_psf_err", "y_psf_err", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err",
        "x_centroid_win", "y_centroid_win", "ra_centroid_win", "dec_centroid_win", "psf_flux", "psf_flux_err",
        "aper04_flux", "aper04_flux_err", "kron_flux", "is_extended", "sharpness", "fwhm", "ellipticity", "segment_area",
        "nn_distance", "det_significance", "warning_flags", "image_flags", "psf_flags", "psf_gof"]
E = pd.read_csv(expf, sep="\t", dtype={"exp": str})
E = E[E.visit.str.startswith(f"r0{pid}") & (E.exptype == "WFI_IMAGE")]
want = {(r.visit, r.exp): r for r in E.itertuples()}  # inventory has one row per exposure (wfi01)
keys = []
with gzip.open(keyf, "rt") as f:
    for line in f:
        k = line.split("\t")[0]
        if not k.endswith("_cat.parquet") or "_p_" in k: continue
        n = k.split("/")[-1].split("_")  # visit, exp, det, filt, cat.parquet
        if (n[0], n[1]) in want: keys.append((k, want[(n[0], n[1])], n[2]))
print(f"{len(keys)} catalogues for {len(want)} imaging exposures", flush=True)
fs = fsspec.filesystem("https")

def get(item):
    k, r, det = item
    for attempt in range(4):
        try:
            with fs.open("https://stpubdata.s3.amazonaws.com/" + k, "rb", block_size=512 * 1024, cache_type="readahead") as f:
                t = pq.read_table(f, columns=COLS, pre_buffer=True).to_pandas()
            t["visit"], t["exp"], t["det"], t["filt"], t["start"], t["exptime"] = r.visit, r.exp, det, r.filt, r.start, r.exptime
            return t
        except Exception as e:
            err = e; time.sleep(2 + 3 * attempt)
    print("FAILED", k, err, flush=True); return None

t0 = time.time(); parts = []
with cf.ThreadPoolExecutor(nth) as ex:
    for i, t in enumerate(ex.map(get, keys)):
        if t is not None: parts.append(t)
        if (i + 1) % 200 == 0: print(f"{i + 1}/{len(keys)} {time.time() - t0:.0f}s", flush=True)
D = pd.concat(parts, ignore_index=True)
D.to_parquet(out, index=False)
print(f"rows {len(D)} from {len(parts)} files; {time.time() - t0:.0f}s; failed {len(keys) - len(parts)}")

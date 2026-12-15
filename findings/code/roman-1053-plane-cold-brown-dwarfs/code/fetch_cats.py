"""Download Roman L4 mosaic catalogues (F062, F129, F184) for one program through fetch.py (one file at a time),
keep only the columns the search uses, delete the original. Resumable: skips cells already reduced.

Usage: python -I fetch_cats.py <loop tools dir> <keys_<pid>_L4.tsv.gz> <out dir> <pid>
Writes <out>/<pid>/<cell>/<visit>_<filter>.parquet and appends one JSON line per file to <out>/<pid>/index.jsonl
(cell, visit, filter, rows, time_mean, exposure_time, s_region, bytes).
"""
import gzip
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

COLS = ["label", "ra", "dec", "ra_psf", "dec_psf", "x_psf", "y_psf", "psf_flux", "psf_flux_err", "aper01_flux",
        "aper01_flux_err", "is_extended", "nn_distance", "psf_flags", "warning_flags", "image_flags", "image_flags2",
        "psf_gof", "fwhm", "sharpness", "roundness1", "segment_area", "det_significance", "dust_ebv"]
META = ["coadd_info.time_mean", "coadd_info.exposure_time", "wcsinfo.s_region"]
BASE = "https://stpubdata.s3.amazonaws.com/"


def main():
    keys_path, out, pid = sys.argv[2], Path(sys.argv[3]), sys.argv[4]
    pat = re.compile(rf"r0{pid}_p_v(\d{{14}})_(\d{{3}}[pm]\d\dx\d\dy\d\d)_(f062|f129|f184)_cat\.parquet$")
    todo = []
    for line in gzip.open(keys_path, "rt"):
        k, size, _ = line.rstrip("\n").split("\t")
        m = pat.search(k)
        if m:
            todo.append((k, int(size), m.group(1), m.group(2), m.group(3)))
    root = out / pid
    root.mkdir(parents=True, exist_ok=True)
    idx = root / "index.jsonl"
    done = set()
    if idx.exists():
        for line in idx.read_text().splitlines():
            r = json.loads(line)
            done.add((r["cell"], r["visit"], r["filter"]))
    tmp = root / "_tmp"
    tmp.mkdir(exist_ok=True)
    n = 0
    for k, size, visit, cell, filt in todo:
        if (cell, visit, filt) in done:
            continue
        raw = fetch.download(BASE + k, tmp / k.rsplit("/", 1)[-1])
        f = pq.ParquetFile(pa.BufferReader(raw.read_bytes()))  # in memory, so Windows can delete the file
        md = f.schema_arrow.metadata or {}
        names = f.schema_arrow.names
        t = f.read(columns=[c for c in COLS if c in names])
        dst = root / cell / f"{visit}_{filt}.parquet"
        dst.parent.mkdir(exist_ok=True)
        pq.write_table(t, dst)
        rec = {"cell": cell, "visit": visit, "filter": filt, "rows": t.num_rows, "bytes": size, "key": k}
        for m in META:
            rec[m] = md.get(("roman.meta." + m).encode(), b"").decode()
        with idx.open("a") as fh:
            fh.write(json.dumps(rec) + "\n")
        raw.unlink()
        n += 1
        if n % 200 == 0:
            print(f"{pid}: {n} new files reduced", flush=True)
    print(f"{pid}: done; {n} new files; {len(todo)} in listing", flush=True)


if __name__ == "__main__":
    main()

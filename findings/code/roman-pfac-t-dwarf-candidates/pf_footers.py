"""PFAC (program 1084) coverage table from the parquet FOOTERS of the per-visit skycell catalogues only (HTTP range reads,
nothing kept but the table). One row per (visit, skycell, filter) catalogue.

Usage: python -I pf_footers.py inv/keys_1084_L4.tsv.gz pf/footers.csv [workers]
"""
import csv, gzip, io, struct, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pyarrow as pa, pyarrow.parquet as pq

BASE = "https://stpubdata.s3.amazonaws.com/"
TAIL = 81920
F = ["coadd_info.exposure_time", "coadd_info.time_first", "coadd_info.time_last", "coadd_info.time_mean",
     "wcsinfo.s_region", "wcsinfo.ra", "wcsinfo.dec", "instrument.optical_element"]


def rng(key, a, b=None):
    h = {"Range": f"bytes={a}" if b is None else f"bytes={a}-{b}", "User-Agent": "python-urllib"}
    for k in range(4):
        try:
            return urllib.request.urlopen(urllib.request.Request(BASE + key, headers=h), timeout=120).read()
        except Exception as e:
            err = e
    raise err


def one(item):
    key, size = item
    try:
        tail = rng(key, f"-{TAIL}")
        n = struct.unpack("<i", tail[-8:-4])[0]
        if n + 8 > len(tail):
            tail = rng(key, size - n - 8, size - 1)
        foot = tail[-(n + 8):]
        md = pq.read_metadata(pa.BufferReader(b"PAR1" + foot))
        kv = {k.decode(): v.decode("utf-8", "replace") for k, v in (md.metadata or {}).items()}
        nm = key.rsplit("/", 1)[1].split("_")
        row = dict(key=key, size=size, visit=nm[2][1:], skycell=nm[3], filter=nm[4], nrows=md.num_rows,
                   nmembers=sum(1 for k in kv if k.startswith("roman.meta.resample.members.")))
        for f in F:
            row[f.split(".")[-1]] = kv.get("roman.meta." + f, "")
        row["romancal"] = kv.get("source_catalog.versions.romancal", "")
        return row
    except Exception as e:
        return dict(key=key, size=size, error=repr(e)[:200])


items = []
with gzip.open(sys.argv[1], "rt") as f:
    for l in f:
        k, s = l.split("\t")[:2]
        if "/L4/r01084_p_v" in k and k.endswith("_cat.parquet"):
            items.append((k, int(s)))
print(len(items), "catalogues", file=sys.stderr)
cols = ["key", "size", "visit", "skycell", "filter", "nrows", "nmembers", "exposure_time", "time_first", "time_last",
        "time_mean", "s_region", "ra", "dec", "optical_element", "romancal", "error"]
nerr = 0
with open(sys.argv[2], "w", newline="") as fo, ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 24) as ex:
    w = csv.DictWriter(fo, cols)
    w.writeheader()
    for i, r in enumerate(ex.map(one, items), 1):
        nerr += "error" in r
        w.writerow(r)
        if i % 1000 == 0:
            print(i, "done,", nerr, "errors", file=sys.stderr, flush=True)
print("finished", len(items), "errors", nerr, file=sys.stderr)

"""Download every dataset-K L4 catalogue (3 visits x 18 detectors) into <outdir>. Resumable."""
import gzip, os, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
inv, outdir = sys.argv[1], sys.argv[2]
VISITS = ("r0108301001001001001", "r0108301002001001001", "r0108301003001001001")
jobs = []
with gzip.open(os.path.join(inv, "keys_1083_L4.tsv.gz"), "rt", encoding="utf-8") as fh:
    for line in fh:
        key, size, _ = line.rstrip("\n").split("\t")
        name = key.rsplit("/", 1)[1]
        if name.startswith(VISITS) and name.endswith("_cat.parquet"):
            jobs.append((key, int(size), os.path.join(outdir, name)))
print("files", len(jobs), "GB", round(sum(j[1] for j in jobs) / 1e9, 2), flush=True)
def get(job):
    key, size, path = job
    if os.path.exists(path) and os.path.getsize(path) == size:
        return 0
    for _ in range(5):
        try:
            urllib.request.urlretrieve("https://stpubdata.s3.amazonaws.com/" + key, path + ".part")
            if os.path.getsize(path + ".part") == size:
                os.replace(path + ".part", path); return 1
        except Exception as e:  # noqa: BLE001
            err = e
    print("FAILED", key, flush=True); return -1
with ThreadPoolExecutor(12) as ex:
    res = list(ex.map(get, jobs))
print("downloaded", res.count(1), "skipped", res.count(0), "failed", res.count(-1), flush=True)

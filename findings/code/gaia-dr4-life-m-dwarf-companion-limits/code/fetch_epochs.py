"""Download DR4 epoch astrometry for every source in a sample csv. 3 concurrent connections (server ~30 s/star),
polluted stars first, then the rest in a seeded random order; retries with backoff. Validates each file.
Usage: python fetch_epochs.py data/s40.csv"""
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

URL = ("https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID={sid}"
       "&DATA_STRUCTURE=DATAMODEL_STANDARD&RELEASE=Gaia%20DR4&FORMAT=csv")
os.makedirs("data/ep", exist_ok=True)
s = pd.read_csv(sys.argv[1], dtype={"source_id": "int64"})
pol = s[s.polluted.astype(bool)].source_id.tolist() if "polluted" in s else []
rest = s[~s.source_id.isin(pol)].source_id.tolist()
np.random.default_rng(1).shuffle(rest)
ids = pol + rest


def get(sid):
    p = f"data/ep/ep_{sid}.csv"
    if os.path.exists(p) and os.path.getsize(p) > 1000:
        return sid, "cached"
    wait = 15
    for attempt in range(6):
        try:
            req = urllib.request.Request(URL.format(sid=sid), headers={"User-Agent": "skydex-analysis"})
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read()
            if not data.startswith(b"solution_id"):
                raise ValueError(data[:120])
            open(p + ".part", "wb").write(data)
            os.replace(p + ".part", p)
            return sid, "ok"
        except Exception as ex:  # noqa
            last = repr(ex)[:200]
            time.sleep(wait)
            wait = min(wait * 2, 300)
    return sid, f"failed {last}"


t0 = time.time()
res = []
with ThreadPoolExecutor(3) as ex:
    for k, r in enumerate(ex.map(get, ids)):
        res.append(r)
        if k % 25 == 0:
            print(k, len(ids), f"{time.time() - t0:.0f}s", sum(1 for x in res if x[1].startswith("failed")), flush=True)
pd.DataFrame(res, columns=["source_id", "status"]).to_csv("data/ep_status_" + os.path.basename(sys.argv[1]), index=False)
print("done", len(ids), "failed", sum(1 for x in res if x[1].startswith("failed")))


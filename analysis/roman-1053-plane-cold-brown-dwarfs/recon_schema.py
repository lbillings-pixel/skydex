"""Recon: download one mosaic catalogue per filter for one sky cell, plus one exposure catalogue; print schema,
metadata and per-filter depth (S/N 5 and 10 magnitudes). No colours are formed.
Usage: python -I recon_schema.py <loop tools dir> <listing tsv.gz> <data dir>"""
import gzip, json, re, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
import pyarrow.parquet as pq, numpy as np
keys = [l.split("\t")[0] for l in gzip.open(sys.argv[2], "rt")]
data = Path(sys.argv[3]); data.mkdir(parents=True, exist_ok=True)
base = "https://stpubdata.s3.amazonaws.com/"
cell = "280m09x40y40"
pick = [k for k in keys if cell in k and k.endswith("_cat.parquet")]
if not pick:
    cell = re.search(r"_(\d{3}[pm]\d\dx\d\dy\d\d)_", [k for k in keys if "_p_v" in k][500]).group(1)
    pick = [k for k in keys if cell in k and k.endswith("_cat.parquet")]
pick += [k for k in keys if re.search(r"/r\d{19}_\d{4}_wfi01_f129_cat\.parquet$", k)][:1]
for k in pick:
    p = fetch.download(base + k, data / "recon" / k.rsplit("/", 1)[-1])
    f = pq.ParquetFile(p); t = f.read().to_pandas()
    print("==", k.rsplit("/", 1)[-1], len(t), "rows")
    md = f.schema_arrow.metadata or {}
    for mk in md: print("  meta key:", mk[:60], len(md[mk]))
    print("  cols:", ", ".join(t.columns[:200]))
    for c in [c for c in t.columns if c.endswith("_flux")][:3]:
        e = c + "_err"
        if e in t:
            sn = t[c] / t[e]
            for lim in (5, 10):
                sel = (sn > lim*0.9) & (sn < lim*1.1) & (t[c] > 0)
                if sel.any(): print(f"  {c}: median flux at S/N~{lim}: {np.median(t[c][sel]):.4g} (n={sel.sum()})")
    print("  ra/dec range:", float(t.ra.min()), float(t.ra.max()), float(t.dec.min()), float(t.dec.max()))

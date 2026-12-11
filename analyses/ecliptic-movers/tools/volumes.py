"""Dataset K volumes by product type, from the MAST product list and the S3 listing (tools/mast_products.py).

Usage: python -I volumes.py <inv_dir> > outputs/phaseB/volumes.txt
"""
import re
import sys
from pathlib import Path

import pandas as pd

inv = Path(sys.argv[1])
p = pd.read_csv(inv / "mast_products.csv")
p["kind"] = p["filename"].map(lambda s: "reference file (CRDS)" if s.startswith("roman_wfi_") else re.sub(r"\.\w+$", "", s).rsplit("_", 1)[-1])
g = p.groupby("kind")["size"].agg(["count", "sum", "median"]).sort_values("sum", ascending=False)
g["sum_GB"] = g["sum"] / 1e9
g["median_MB"] = g["median"] / 1e6
print("MAST (all PUBLIC):", len(p), "files,", round(p["size"].sum() / 1e12, 3), "TB")
print(g[["count", "sum_GB", "median_MB"]].round(2).to_string())
print("access values:", p["access"].value_counts().to_dict() if "access" in p else "n/a")
s = pd.read_csv(inv / "s3_keys.tsv", sep="\t", names=["key", "size", "lm"])
s["level"] = s["key"].str.split("/").str[3]
s["kind"] = s["key"].map(lambda k: re.sub(r"\.\w+$", "", k.rsplit("/", 1)[1]).rsplit("_", 1)[-1])
g2 = s.groupby(["level", "kind"])["size"].agg(["count", "sum"])
g2["sum_GB"] = g2["sum"] / 1e9
print("\nS3 s3://stpubdata/roman/public/1083/ (Dataset K visits only):", len(s), "keys,", round(s["size"].sum() / 1e9, 1), "GB")
print(g2[["count", "sum_GB"]].round(2).to_string())
l3 = s[s.level == "L3"]
cells = l3["key"].str.extract(r"_p_v(\d{14,15})_([0-9a-z]+)_(f\d+)_")
print("\nL3 skycells:", cells[1].nunique(), "cells; coadds per filter:", cells.drop_duplicates().groupby(2).size().to_dict())
print("last-modified range:", s["lm"].min(), s["lm"].max())

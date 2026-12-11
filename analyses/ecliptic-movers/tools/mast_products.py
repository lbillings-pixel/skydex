"""Dataset K: MAST exposure rows and every product file MAST serves for them (name, size), plus an S3 listing.

Usage: python -I mast_products.py <outdir>
Writes <outdir>/mast_exposures.ecsv, mast_products.csv, s3_keys.tsv (key, size, last_modified).
"""
import sys
from pathlib import Path

from romankit import mast, s3

K_PATTERN = "r0108301*"          # pass 001 of plan 01 = CAR-916.1/2/3 (visits ...001/002/003001001)
K_VISITS = ("r0108301001001001001", "r0108301002001001001", "r0108301003001001001")


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    t = mast.query_exposures(K_PATTERN)
    t = t[[str(s)[:20] in K_VISITS for s in t["fileSetName"]]]
    t.write(out / "mast_exposures.ecsv", overwrite=True)
    print("exposure x detector rows:", len(t), flush=True)
    p = mast.product_list(t)
    cols = [c for c in ("filename", "size", "access", "dataURI", "dataset") if c in p.colnames]
    p[cols].write(out / "mast_products.csv", format="ascii.csv", overwrite=True)
    print("product files:", len(p), flush=True)
    with open(out / "s3_keys.tsv", "w", encoding="utf-8") as fh:
        n = 0
        for level in ("L2", "L3", "L4"):
            for key, size, lm in s3.walk(f"roman/public/1083/{level}/"):
                name = key.rsplit("/", 1)[1]
                if any(v in name for v in K_VISITS) or "_v01001001001001_" in name or "_v01001002001001_" in name or "_v01001003001001_" in name:
                    fh.write(f"{key}\t{size}\t{lm}\n")
                    n += 1
    print("S3 keys for K:", n, flush=True)


if __name__ == "__main__":
    main()

"""Galactic position of every searched sky cell: the median position of the cell's two-visit matched sources (a proxy
for the cell centre; the catalogue metadata that held the exact centres was deleted after the run). Output: one row per
searched cell (calib_cells.csv status ok) with n, ra, dec, l, b.

Usage: python -I cell_lb.py <sel dir with pairs.parquet and calib_cells.csv> <out csv>
"""
import math
import sys
from pathlib import Path

import pandas as pd

# ICRS -> Galactic rotation (Hipparcos convention)
RM = ((-0.0548755604162154, -0.8734370902348850, -0.4838350155487132),
      (0.4941094278755837, -0.4448296299600112, 0.7469822444972189),
      (-0.8676661490190047, -0.1980763734312015, 0.4559837761750669))


def lb(ra, dec):
    a, d = math.radians(ra), math.radians(dec)
    v = (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))
    g = [sum(RM[i][j] * v[j] for j in range(3)) for i in range(3)]
    return math.degrees(math.atan2(g[1], g[0])) % 360, math.degrees(math.asin(g[2]))


def main():
    sel = Path(sys.argv[1])
    ok = pd.read_csv(sel / "calib_cells.csv")
    ok = set(ok[ok.status.str.startswith("ok")].cell)
    p = pd.read_parquet(sel / "pairs.parquet", columns=["cell", "ra_A", "dec_A"])
    m = p[p.cell.isin(ok)].groupby("cell").agg(n=("ra_A", "size"), ra=("ra_A", "median"), dec=("dec_A", "median")).reset_index()
    m[["l", "b"]] = [lb(r, d) for r, d in zip(m.ra, m.dec)]
    m.round(5).to_csv(sys.argv[2], index=False)
    print(len(m), "cells; l", round(m.l.min(), 2), "-", round(m.l.max(), 2), "; b", round(m.b.min(), 2), "to", round(m.b.max(), 2))


if __name__ == "__main__":
    main()

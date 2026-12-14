"""Median, min and max F129-F184 (AB) by spectral type from Sanghi et al. 2024 synthetic Roman photometry.
Usage: python -I synth_colours.py <sanghi2024_synth_phot.csv> <out.csv>"""
import sys
import pandas as pd
t = pd.read_csv(sys.argv[1])
t["c"] = t.Roman_F129 - t.Roman_F184
g = t.groupby(t["Spectral Type"].round()).c.agg(["size", "median", "min", "max"]).round(3)
g.to_csv(sys.argv[2]); print(g.to_string())
ml = t[t["Spectral Type"] < 20]
print("M6-L9: medians", g.loc[g.index < 20, "median"].min(), "..", g.loc[g.index < 20, "median"].max(), "; min single", round(ml.c.min(), 3))

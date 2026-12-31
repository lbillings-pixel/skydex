"""list after amendment A8: 'appeared' sources that UKIDSS (another epoch or frame set) or 2MASS shows within 1 mag are gaps of the UKIDSS catalogue and are set apart
usage: mainlist.py <list_opened.csv> <appeared.csv> <out main list csv> <out gaps csv> <out targets csv>"""
import sys
import pandas as pd
E, a = pd.read_csv(sys.argv[1]), pd.read_csv(sys.argv[2])
g = a[a.seen_before.isin(["UKIDSS other epoch and 2MASS", "UKIDSS other epoch", "2MASS"])]
M = E[~E.id.isin(g.id)].reset_index(drop=True)
M.to_csv(sys.argv[3], index=False)
g[["id", "ra", "dec", "k26", "tier", "epoch", "uk_dk", "uk_year", "tm_dk", "seen_before"]].to_csv(sys.argv[4], index=False)
M[["id", "ra", "dec"]].rename(columns={"id": "name"}).to_csv(sys.argv[5], index=False)
print("opened", len(E), "set apart", len(g), "left", len(M))
print(M.groupby(["kind", "tier"]).size().to_string())
print("known", M.known.notna().sum(), "| within 1 arcsec of a listed young star", (M.dyoung < 1).sum())

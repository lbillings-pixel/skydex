"""mock list (18 known variables, UKIDSS values of Lucas+2017, INVENTED Roman values) to run classify.py once before the real list exists"""
import sys, numpy as np, pandas as pd
R, L = sys.argv[1], pd.read_csv(sys.argv[2]); n = len(L); r = np.random.default_rng(5); up = r.random(n) < .5
k1 = L.Komag.where(up, L.Kcmag); k2 = L.Kcmag.where(up, L.Komag); k26 = np.where(up, k2 - 2, k2 + 2)
E = pd.DataFrame(dict(id=[f"N{i+1:03d}" for i in range(n)], ra=L._RAJ2000, dec=L._DEJ2000, kind=np.where(up, "brighter", "fainter"), tier="A", k1=k1, e1=.02, b1=0, k2=k2, e2=.02, b2=0, h=k1 + .8, j=k1 + 2.3, k26=k26, s=k26, y=k26, known="mock")); E.loc[3, ["k2", "e2"]] = np.nan; E.loc[5, "h"] = np.nan
E.to_csv(R + "/data/mock/list.csv", index=False); pd.DataFrame(dict(main_id=["mock giant"], ra=[E.ra[2]], dec=[E.dec[2]], otype=["Mi*"], sp_type=[""], nbref=[1])).to_csv(R + "/data/mock/simbad.tsv", sep="\t", index=False)
v = pd.read_csv(R + "/data/wise_known/visits.csv"); m = dict(zip(L.UGPS, E.id)); v["name"] = v.name.map(m); print("visits without a match", v.name.isna().sum(), "of", len(v)); v.to_csv(R + "/data/mock/visits.csv", index=False)

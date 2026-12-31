"""changes planted in the UKIDSS value of ordinary stars of the calibration detector, whole pipeline after matching. usage: plant_test.py <W> <u> <match> <tmass> <halo>"""
import sys, json, glob
import numpy as np, pandas as pd
sys.path.insert(0,sys.argv[1]); import select_k as S
U=json.load(open(sys.argv[1]+"/RULES.json")); tm=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[4]+"/s*.csv"))],ignore_index=True); H=json.load(open(sys.argv[5])); g=pd.DataFrame(dict(ra=[0.],dec=[0.],pmra=[0.],pmdec=[0.],ref_epoch=[2017.5])); u0=pd.read_parquet(sys.argv[2])
from scipy.spatial import cKDTree
P=S.xy(u0.ra,u0.dec); T=cKDTree(P)  # every copy of the star (overlapping frame sets) gets the change
for dm in (1.2,1.5,-1.2,-1.5):   # +: the star was fainter in 2006, so it brightened
    for lo,hi in ((12.6,14),(14,15.4),(15.4,17.4)):
        u=u0.copy(); r=np.random.default_rng(5); q=np.flatnonzero(u.k1.between(lo,hi)&u.b1.isin([0,64])); q=r.choice(q,min(150,len(q)),replace=False)
        if dm<0: q=q[u.k1.values[q]+dm>11.6]
        u["planted"]=False; u.loc[u.index[q],"planted"]=True; c=np.unique(np.concatenate([np.asarray(j,int) for j in T.query_ball_point(P[q],.5)])); u.loc[u.index[c],"k1"]+=dm; u.to_parquet("_tmp_u.parquet"); uu,m,x=S.load(U,"_tmp_u.parquet",sys.argv[3]); sig={e:S.scatter(x,e,U) for e in (1,2)}; X=S.run(U,x,tm,H,sig,g,[[7,8,1]]); p=X[X.planted&X.clear]; b=p[p.st1==0]; w="no usable value %d, light still there (0.8 arcsec) %d"%((b.t1=="").sum(),((b.y-b.k1>=1)&(b.ya-b.k1<1)).sum()); print("%+.1f K %.1f-%.1f"%(dm,lo,hi),"planted",len(p),"found",round((p.st1==np.sign(dm)).mean(),2),"missed: new value fainter than 16.5",int((np.minimum(b.s,b.k1)>16.5).sum()),"|",w)
import os; os.remove("_tmp_u.parquet")

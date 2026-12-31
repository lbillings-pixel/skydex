"""test sample for the class rules: listed young stars and ordinary 2MASS stars of the field (no Roman value involved). usage: testsample.py <data dir> <out csv>"""
import sys, glob
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
D=Path(sys.argv[1]); y=pd.read_parquet(D/"young.parquet"); t=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(D/"tmass/s*.csv")))],ignore_index=True).drop_duplicates(["ra","dec"])
c=np.cos(np.radians(44.3)); P=lambda a:np.c_[a.ra*c*3600,a.dec*3600]
for k in ("j","h","k"): t[k+"_m"]=pd.to_numeric(t[k+"_m"],errors="coerce"); t[k+"_cmsig"]=pd.to_numeric(t[k+"_cmsig"],errors="coerce")
d,_=cKDTree(P(y)).query(P(t)); q=t[(d>60)&t.ph_qual.str.match("[AB][AB]A")&t.k_m.between(9,14)&(t.cc_flg.astype(str).str.zfill(3)=="000")]
f=q.sample(3000,random_state=5); dd,i=cKDTree(P(t)).query(P(y)); m=t.iloc[i].reset_index(drop=True); m.loc[dd>1.0,["j_m","h_m","k_m"]]=np.nan
a=pd.DataFrame(dict(name=[f"Y{i}" for i in range(len(y))],ra=y.ra,dec=y.dec)).join(m[["j_m","j_cmsig","h_m","h_cmsig","k_m","k_cmsig"]]); b=f[["ra","dec","j_m","j_cmsig","h_m","h_cmsig","k_m","k_cmsig"]].reset_index(drop=True); b.insert(0,"name",[f"F{i}" for i in range(len(b))])
pd.concat([a,b]).to_csv(sys.argv[2],index=False); print(len(a),a.k_m.notna().sum(),len(b),"of",len(q))

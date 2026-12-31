"""synthetic movers on the calibration detector. usage: mover_test.py make <u.parquet> <out> | eval <W> <RULES> <u2> <match dir> <tmass dir> <halo.json>"""
import sys, json, glob
import numpy as np, pandas as pd
if sys.argv[1]=="make":
    u=pd.read_parquet(sys.argv[2]); r=np.random.default_rng(4); q=np.flatnonzero(u.k1.between(12.8,16)&u.b1.isin([0,64])); s=r.choice(q,min(200,len(q)),replace=False); a=r.uniform(0,2*np.pi,len(s)); d=r.uniform(1.2,3.5,len(s)); u["shift"]=0.
    from scipy.spatial import cKDTree
    c=np.cos(np.radians(44.37)); P=np.c_[u.ra*c,u.dec]*3600; J=cKDTree(P).query_ball_point(P[s],.5); ra,de,sh=u.ra.values.copy(),u.dec.values.copy(),np.zeros(len(u))
    for j,aa,dd in zip(J,a,d):  # every copy of the star moves
        ra[j]=u.ra.values[j]+dd*np.cos(aa)/3600/c; de[j]=u.dec.values[j]+dd*np.sin(aa)/3600; sh[j]=dd
    u["ra"],u["dec"],u["shift"]=ra,de,sh; u.to_parquet(sys.argv[3]); print(len(u),len(s))
else:
    sys.path.insert(0,sys.argv[2]); import select_k as S
    U=json.load(open(sys.argv[3])); u,m,x=S.load(U,sys.argv[4],sys.argv[5]); tm=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[6]+"/s*.csv"))]); g=pd.DataFrame(dict(ra=[0.],dec=[0.],pmra=[0.],pmdec=[0.],ref_epoch=[2017.5]))
    sig={e:S.scatter(x,e,U) for e in (1,2)}; X=S.run(U,x,tm,json.load(open(sys.argv[7])),sig,g,[[7,8,1]]); q=X["shift"]>0; v=q&X.clear&(X.t1!="")
    print("moved stars in the detector",q.sum(),"usable",v.sum(),"called mover",(X.mover&v).sum(),"left as change",((X.st1!=0)&v).sum(),"neither",(~X.mover&(X.st1==0)&v).sum()); o=~q&(X.t1!="")&X.clear; print("not moved",o.sum(),"called mover",(X.mover&o).sum(),"change",((X.st1!=0)&o).sum()); print(X[v&(X.st1!=0)][["k1","s","y","shift","mv1","st1","b1","nnear"]].round(2).to_string())

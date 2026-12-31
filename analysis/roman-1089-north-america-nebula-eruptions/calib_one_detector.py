"""calibration on one detector, ordinary stars. usage: cal1.py <viz tsv> <roman parquet>"""
import sys,numpy as np,pandas as pd,pyarrow.parquet as pq
from scipy.spatial import cKDTree
L=[l.split("\t") for l in open(sys.argv[1],encoding="utf-8",errors="replace").read().splitlines() if l and l[0]!="#"]
u=pd.DataFrame(L[3:],columns=L[0]).apply(lambda s:pd.to_numeric(s.str.strip(),errors="coerce") if s.name not in("UGPS",) else s)
r=pq.read_table(sys.argv[2]).to_pandas(); r=r[(r.psf_flux>0)&np.isfinite(r.ra_psf)&np.isfinite(r.dec_psf)].reset_index(drop=True); r["k"]=31.4-2.5*np.log10(r.psf_flux)
x0,y0=314.7516,44.3726; c=np.cos(np.radians(y0)); P=lambda a,d:np.c_[(a-x0)*c*3600,(d-y0)*3600]
pr=P(r.ra_psf,r.dec_psf); pu=P(u.RAICRS,u.DEICRS); T=cKDTree(pr)
inside=(T.query(pu)[0]<3); u=u[inside].reset_index(drop=True); pu=pu[inside]; print("ukidss in detector",len(u),"K1",u.Kmag1.notna().sum())
print(u[["cl","Kcl1","Kflag1","m","mStat"]].describe().loc[["min","max"]].to_dict(),u.Kflag1.value_counts().head(6).to_dict(),u.m.value_counts().to_dict())
# brightest Roman source within 0.7 arcsec, then offset
d,i=T.query(pu); g=(u.Kmag1.between(12.5,16))&(d<.8); off=np.median(pr[i[g]]-pu[g],0); print("offset",off); 
d,i=T.query(pu+off)
fl=r.psf_flux.values
def best(p,rad):
    J=T.query_ball_point(p,rad); return np.array([max(j,key=lambda q:fl[q]) if j else -1 for j in J]),J
b,J=best(pu+off,.6); _,J2=best(pu+off,2.0)
# gaussian PSF sigma from fwhm .85, aperture radius 1 arcsec: fraction inside against offset
s=.85/2.355; q=np.random.default_rng(1).normal(0,s,(200000,2)); w=np.array([(np.hypot(q[:,0]-o,q[:,1])<1).mean() for o in np.arange(0,2.6,.1)]); w/=w[0]
W=lambda D:np.interp(D,np.arange(0,2.6,.1),w)
syn=np.array([sum(fl[j]*W(np.hypot(*(pr[j]-pu[n]-off))) for j in J2[n]) if J2[n] else np.nan for n in range(len(u))])
u["single"]=np.where(b>=0,r.k.values[b],np.nan); u["syn"]=31.4-2.5*np.log10(syn); u["ext"]=r.is_extended.values[b]; u["pf"]=r.psf_flags.values[b]; u["gof"]=r.psf_gof.values[b]
u["jk"]=u.Jmag-u.Kmag1; u["hk"]=u.Hmag-u.Kmag1
k=u.Kmag1; ok=(u.Kflag1<256)
for lo in np.arange(9,19,.5):
    m=k.between(lo,lo+.5)&ok&u.single.notna()
    if m.sum()>5:
        A=(u.single-k)[m]; B=(u.syn-k)[m]; M=lambda z:(z.median(),1.48*(z-z.median()).abs().median()); print("K %4.1f n %4d single-K %.3f +- %.3f  syn-K %.3f +- %.3f  |syn|>.5 %3d >1 %3d  |single|>1 %3d  no match %d ext %.2f"%(lo,m.sum(),*M(A),*M(B),((B-B.median()).abs()>.5).sum(),((B-B.median()).abs()>1).sum(),((A-A.median()).abs()>1).sum(),(k.between(lo,lo+.5)&ok&u.single.isna()).sum(),u.ext[m].mean()))
m=k.between(12.8,16)&ok&u.single.notna()&u.hk.notna(); D=(u.syn-k)[m]
for a in np.arange(0,3,.2):
    q=m&u.hk.between(a,a+.2); 
    if q.sum()>4: z=(u.syn-k)[q]; print("H-K %.1f n %d F213-K %.3f +- %.3f"%(a,q.sum(),z.median(),1.48*(z-z.median()).abs().median()))
u.to_pickle(sys.argv[3])
z=(u.syn-k); q=k.between(11.5,16.5)&((z-1.95).abs()>.6); print(u[q][["RAICRS","DEICRS","Jmag","Hmag","Kmag1","single","syn","Kcl1","Kflag1","ext","gof"]].round(3).to_string())
q=k.between(11.5,16.5); o=q&((z-1.95).abs()>.6); print("COUNT of",q.sum(),"outliers",o.sum(),"unflagged",(o&(u.Kflag1==0)).sum(),"deblend bit only",(o&(u.Kflag1==16)).sum())

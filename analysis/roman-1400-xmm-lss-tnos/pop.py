import sys,json,numpy as np
sys.path.insert(0,sys.argv[1]); d=sys.argv[2]
from run_search import *; from plant import tan_poly,inside
r=[q for q in json.load(open(d+"/real3.json")) if q["n"]>=6 and len(q["epochs"])>=3]
X=json.load(open(d+"/dev_exp.json")); 
xr=(min(q["x"] for q in r),max(q["x"] for q in r)); print("n",len(r))
def hist(v,b): return list(zip(b[:-1],np.histogram(v,b)[0].tolist()))
D=np.array([q["dist"] for q in r]); print("dist",hist(D,[7.9,8.2,10,15,20,25,30,35,40,45,50,60,80,120,301]))
m=[]
for q in r:
    e=np.array(q["ep"]); mm=np.array(q["mag"]); a=[mm[e==k].mean() if (e==k).any() else np.nan for k in range(6)]; m.append(a)
m=np.array(m); f=np.nanmean(m[:,[0,2]],1); w=np.nanmean(m[:,[1,3]],1)
print("F146 mag",hist(w[np.isfinite(w)],[21,23,24,24.5,25,25.5,26,26.5,27,28])); print("F087-F146 pct",np.nanpercentile(f-w,[5,25,50,75,95]).round(2),"F087-F129",np.nanpercentile(f-m[:,4],[5,50,95]).round(2),"F087-F106",np.nanpercentile(f-m[:,5],[5,50,95]).round(2))
print("rate",hist([q["rate"] for q in r],[0,.3,.6,1,1.3,1.6,1.9,2.2,3,4,6.5]),"chi2dof",np.percentile([q["chi2"]/q["dof"] for q in r],[5,50,95]).round(2))
# area of the strip covered with 2+ exposures in 3+ epochs
rng=np.random.default_rng(0); Z=np.load(d+"/dev.npz"); lo=[Z["x"].min(),Z["y"].min()]; hi=[Z["x"].max(),Z["y"].max()]; n=40000; px=rng.uniform(lo[0],hi[0],n); py=rng.uniform(lo[1],hi[1],n); c=np.zeros((n,6),int)
for e in X: c[inside(tan_poly(e),px,py),e["epoch"]]+=1
A=(hi[0]-lo[0])*(hi[1]-lo[1])/3600**2; print("area 3+ epochs with 2+ exp: %.2f deg2; any %.2f"%(((c>=2).sum(1)>=3).mean()*A,(c.sum(1)>0).mean()*A))
xy=np.array([(q["x"],q["y"]) for q in r]); dd=np.hypot(*(xy[:,None]-xy[None]).transpose(2,0,1)); np.fill_diagonal(dd,1e9); i=np.argwhere(dd<90); print("pairs closer than 90 arcsec:",[(int(a),int(b),round(dd[a,b],1),r[a]["rate"],r[b]["rate"],r[a]["epochs"],r[b]["epochs"],r[a]["n"],r[b]["n"],round(w[a],2),round(w[b],2)) for a,b in i if a<b])
for q,a,b in sorted(zip(r,f,w),key=lambda z:z[0]["dist"]): print(q["n"],q["epochs"],"D",q["dist"],"rate",q["rate"],"F087 %.2f F146 %.2f"%(a,b),"chi %.1f/%d"%(q["chi2"],q["dof"]),q["x"],q["y"])

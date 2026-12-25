import sys,json,numpy as np; sys.path.insert(0,sys.argv[1]); d=sys.argv[2]
P=json.load(open(d+"/plant1.json")); g={k:np.array(v) for k,v in P.items()}
z=((g["cover"]>=2).sum(1)>=4)&(g["mag"]<25.5)
for a,b in ((0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,8),(8,20)):
    q=z&(g["rate"]>=a)&(g["rate"]<b); print("rate",a,b,q.sum(),"%.2f"%(g["rec"][q]>0).mean() if q.any() else "", "chi2dof",np.round(np.nanmedian(g["chi2dof"][q]),2) if (g["rec"][q]>0).any() else "")
q=z&(g["rec"]>0); print("rec dets vs covered",np.median(g["rec"][q]/g["cover"][q].sum(1)))
# residuals of real chains
from run_search import *; from link import DIST,ARC
Z=np.load(d+"/dev.npz"); T={k:Z[k] for k in Z.files}; near=np.load(d+"/near.npz")["near"]; X=json.load(open(d+"/dev_exp.json")); k=select(T,near); L=linker(T,X,k); inv=np.full(len(k),-1); inv[np.where(k)[0]]=np.arange(k.sum())
ra=[];
for r in json.load(open(d+"/real2.json")):
    if r["n"]<10: continue
    i=inv[r["rows"]]; f=L.dofit(i); gg=ARC/DIST[int(f[1])]
    v=np.array([f[3],f[5]])-gg*L.vobs; v/=np.hypot(*v)
    dx=L.x[i]-(f[2]+f[3]*L.t[i]-gg*L.ox[i]); dy=L.y[i]-(f[4]+f[5]*L.t[i]-gg*L.oy[i])
    al=dx*v[0]+dy*v[1]; ac=-dx*v[1]+dy*v[0]
    for j,q in enumerate(i): ra.append((al[j],ac[j],L.s[q],r["sn"][j],L.ep[q],r["rate"]))
ra=np.array(ra); mad=lambda v:1.4826*np.median(abs(v-np.median(v)))
print(len(ra),"residuals: along mas",1000*mad(ra[:,0]),"across",1000*mad(ra[:,1]),"assumed",1000*np.median(ra[:,2]),"norm along %.2f across %.2f"%(mad(ra[:,0]/ra[:,2]),mad(ra[:,1]/ra[:,2])))
for lo,hi in((4,8),(8,12),(12,20),(20,60)):
    q=(ra[:,3]>lo)&(ra[:,3]<hi); print("SN",lo,hi,q.sum(),"along %.1f across %.1f assumed %.1f mas"%(1000*mad(ra[q,0]),1000*mad(ra[q,1]),1000*np.median(ra[q,2])))
for e in range(6):
    q=ra[:,4]==e; print("epoch",e,q.sum(),"median along %.1f across %.1f mas; norm %.2f %.2f"%(1000*np.median(ra[q,0]),1000*np.median(ra[q,1]),mad(ra[q,0]/ra[q,2]),mad(ra[q,1]/ra[q,2])))

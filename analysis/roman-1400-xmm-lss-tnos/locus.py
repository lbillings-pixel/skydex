import sys,json,numpy as np
from scipy.spatial import cKDTree
Z=np.load(sys.argv[1]); T={k:Z[k] for k in Z.files}; N=np.load(sys.argv[2]); near=N["near"]
sn=T["psf_flux"]/T["psf_flux_err"]; xy=np.c_[T["x"],T["y"]]; conc=T["aper02_flux"]/T["aper04_flux"]
# star seeds: S/N 25-120, gof<1.6 -> matched detections of the same star in OTHER epochs, any S/N; keep stars whose seeds agree in >=3 images
seed=np.where((sn>25)&(sn<150)&(T["psf_gof"]<1.7)&(T["sharpness"]>0.3))[0]
c=cKDTree(xy[seed]); cnt=np.array([len(v) for v in c.query_ball_point(xy[seed],0.03)]); seed=seed[cnt>=3]; print("star seed dets",len(seed))
d,_=cKDTree(xy[seed]).query(xy,distance_upper_bound=0.04,workers=-1); star=np.isfinite(d)
tr=(near>0.25)
BIN=((5,7),(7,10),(10,20),(20,50),(50,150))
# faint proxy: moderately faint stars = seeds in one filter, faint in another
for e,nm in enumerate(["61F087","61F146","62F087","62F146","72F129","72F106"]):
    for lo,hi in BIN:
        s=star&(T["ep"]==e)&(sn>lo)&(sn<hi); t=tr&(T["ep"]==e)&(sn>lo)&(sn<hi)
        if s.sum()<30: continue
        pr=lambda v:"%s | %s"%(np.nanpercentile(v[s],[2,50,98]).round(2),np.nanpercentile(v[t],[5,50,95]).round(2))
        print(nm,lo,hi,s.sum(),t.sum(),"gof",pr(T["psf_gof"]),"sharp",pr(T["sharpness"]),"semi",pr(T["semimajor"]),"conc",pr(conc),"b11 %.2f|%.2f b12 %.2f|%.2f pf0 %.2f|%.2f"%(((T["image_flags"][s]>>11)&1).mean(),((T["image_flags"][t]>>11)&1).mean(),((T["image_flags"][s]>>12)&1).mean(),((T["image_flags"][t]>>12)&1).mean(),(T["psf_flags"][s]&1).mean(),(T["psf_flags"][t]&1).mean()))

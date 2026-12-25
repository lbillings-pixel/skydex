import sys,json,numpy as np
from scipy.spatial import cKDTree
Z=np.load(sys.argv[1]); T={k:Z[k] for k in Z.files}; X=json.load(open(sys.argv[1].replace(".npz","_exp.json")))
sn=T["psf_flux"]/T["psf_flux_err"]; xy=np.c_[T["x"],T["y"]]
near=np.full(len(sn),9.0,np.float32); nep=np.zeros(len(sn),np.int8)
trees={e:cKDTree(xy[T["ep"]==e]) for e in range(6)}
for e in range(6):
    i=np.where(T["ep"]==e)[0]
    for o in range(6):
        if o==e: continue
        d,_=trees[o].query(xy[i],distance_upper_bound=0.6,workers=-1)
        near[i]=np.minimum(near[i],np.where(np.isfinite(d),d,9)); nep[i]+=np.isfinite(d)&(d<0.15)
np.savez(sys.argv[2],near=near,nep=nep)
nim=np.bincount(T["ep"],minlength=6)*0+np.array([sum(x["epoch"]==e for x in X) for e in range(6)])
for r in (0.05,0.1,0.15,0.25,0.4,0.6): print("no other-epoch source within",r,"per image, by epoch",np.round(np.bincount(T["ep"][near>r],minlength=6)/nim,1), "SN>5:",np.round(np.bincount(T["ep"][(near>r)&(sn>5)],minlength=6)/nim,1))
q=(near>0.25)&(sn>5)
for n,v in (("gof",T["psf_gof"]),("sharp",T["sharpness"]),("semimaj",T["semimajor"]),("sn",sn),("nn",T["nn_distance"])): print(n,np.nanpercentile(v[q],[5,25,50,75,95]).round(2))
for c in ("image_flags","psf_flags","warning_flags"):
    print(c,{b:(round(float(((T[c][q]>>b)&1).mean()),3),round(float(((T[c]>>b)&1).mean()),3)) for b in range(31) if ((T[c][q]>>b)&1).any()})

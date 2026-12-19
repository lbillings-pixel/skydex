"""Chance rate of a JPB match. argv: src(jpb_fit.py) full_dir positions ephem out JPBname objid nshift seed tlimit_s
Trial 0 is unshifted. Later trials move the three positions together by 20-120 arcsec (uniform) in a random direction."""
import sys,json,copy,time
src,F_,PJ_,EPH_,out_,nm,oid,n,seed,tl=sys.argv[1:11]
s=open(src,encoding="utf8").read(); s=s[:s.index('if __name__')]
sys.argv=["x",F_,PJ_,EPH_,out_]
exec(s)
base=[o for o in obj if o['id']==oid][0]; rng=np.random.default_rng(int(seed)); t0=time.time(); R=[]
for t in range(int(n)+1):
    if time.time()-t0>float(tl): print("time limit",flush=True); break
    o=copy.deepcopy(base); a=rng.uniform(20,120); th=rng.uniform(0,2*np.pi)
    dx,dy=(0,0) if t==0 else (a*np.cos(th),a*np.sin(th))
    o['ra']=[x+dx/3600/np.cos(np.radians(base['dec'][0])) for x in o['ra']]; o['dec']=[y+dy/3600 for y in o['dec']]
    obj=[o]; globals()['obj']=obj
    b=job(nm)[0][4]; R.append([round(dx,1),round(dy,1),*map(float,b)]); print(nm,oid,seed,t,round(dx),round(dy),"chi2 %.2f dof %d a %.1f e %.3f i %.2f d %.2f"%tuple(b),round(time.time()-t0),flush=True)
    json.dump(dict(pair=[nm,oid],seed=int(seed),cols=["dra_arcsec","ddec_arcsec","chi2","dof","a","e","i","d"],rows=R),open(out_,"w"))

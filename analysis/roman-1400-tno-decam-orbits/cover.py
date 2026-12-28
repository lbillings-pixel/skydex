"""Positions and archive metadata only: for sampled allowed orbits, the share of nights/exposures on a planned detector, and on ANY archive detector."""
import json,sys; from pathlib import Path; import numpy as np
sys.path.insert(0,sys.argv[1]); import orbit as o
D=Path(sys.argv[2]); R=o.Ref(D/"ref"); rng=np.random.default_rng(3)
S=json.load(open(D/"step1.json"))["objects"]; dec=json.load(open(sys.argv[3])); dec=dec[1:] if isinstance(dec,list) else dec; meta={r["md5sum"]:r for r in dec}
for y in (2025,2024):
  P=json.load(open(D/f"plan{y}.json")); tot=set(); have=set()
  for q in S:
    rows=P.get(q["id"]) or []
    if not rows: continue
    B=np.array(q["B"]); p=np.array(q["p"]); L=np.linalg.cholesky(np.array(q["cov"])); U=[]
    while len(U)<400:
      e=rng.normal(size=6)
      if e@e<9 and o.energy(p+L@e,B,R)[0]<0: U.append(p+L@e)
    H={}
    for h in json.load(open(D/f"hdu/{q['id']}_{y}.json"))[1:]:
      m=h.get("md5sum") or h.get("file:md5sum"); H[(m,int(float(h["hdu:hdu_idx"]))+1)]=h
    X={r["md5"]:r["utc"] for r in rows}; sel={(r["md5"],r["hdu"]) for r in rows}
    # every exposure of the season, one version each, that the archive search returned
    g=lambda h,k: float(h["hdu:"+k]); T={}
    mjd=lambda s:(np.datetime64(s.replace("Z","")[:23],"ms")-np.datetime64("1858-11-17T00:00:00","ms")).astype(float)/86400000.
    best={}
    for (m,_),h in H.items():
      r=meta.get(m)
      if not r or r["ifilter"][0] not in "gri" or (r["exposure"] or 0)<30 or (r["release_date"] or "9")[:10]>"2026-12-27": continue
      k=(r["dateobs_center"][:19],r["ifilter"][0]); v=(r["archive_filename"].split("/")[-1],m); best[k]=max(best.get(k,("","")),v)
    ok={v[1] for v in best.values()}
    K=[k for k in H if k[0] in ok]; t=np.array([mjd(meta[k[0]]["dateobs_center"]) for k in K]); ut,inv=np.unique(t,return_inverse=True); W=o.path(np.array(U),B,ut,R.ctio(ut),R)
    a=np.zeros(400); b=np.zeros(400); need=set()
    for k,j in zip(K,inv):
      h=H[k]; ra,de=o.sky(W[:,j],B); ins=(ra>g(h,"ra_min")+.004)&(ra<g(h,"ra_max")-.004)&(de>g(h,"dec_min")+.004)&(de<g(h,"dec_max")-.004)
      b+=ins; a+=ins*(k in sel)
      if ins.mean()>=.02: need.add(k)
    tot|=need|sel; have|=sel; f=a/np.maximum(b,1)
    print(y,q["id"],"exposures available per orbit %.0f"%np.median(b),"| share on planned detectors: median %.2f, 10%% %.2f, min %.2f"%(np.median(f),np.quantile(f,.1),f.min()),"| detectors planned",len(sel),"needed",len(need|sel),flush=True)
  print(y,"ALL planned",len(have),"needed",len(tot),"GB",round(len(tot)*5.2e-3,1),"exposures",len({k[0] for k in tot}))

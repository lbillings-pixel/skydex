"""Vega zero points of the ESO aperture magnitudes, per band, from bright point sources in common with VSA (group medians only)."""
import sys,csv,io,json,urllib.parse,numpy as np
sys.path.insert(0,sys.argv[4]); import fetch  # loop/tools
from scipy.spatial import cKDTree
from pathlib import Path
c=np.cos(np.radians(-4.85)); out={}
for lo,hi in((34.3,34.6),(35.2,35.5),(36.4,36.7)):
    p=Path(sys.argv[2])/f"col_{lo}.csv"
    if not p.exists():
        q=f"SELECT ra,dec,zAperMag3,yAperMag3,jAperMag3,hAperMag3,ksAperMag3 FROM VIDEODR5.videoSource WHERE ra BETWEEN {lo} AND {hi} AND dec BETWEEN -5.2 AND -4.6 AND ksAperMag3 BETWEEN 14 AND 19.5"
        p.write_bytes(fetch.get("http://tap.roe.ac.uk/vsa/sync?"+urllib.parse.urlencode({"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","MAXREC":"100000","QUERY":q}),timeout=300))
    v=[{k.strip('"'):y for k,y in x.items()} for x in csv.DictReader(open(p))]
    r=[x for a in range(round(lo*100),round(hi*100)+1,5) if Path(f"{sys.argv[1]}/v_{a}.csv").exists() for x in csv.DictReader(open(f"{sys.argv[1]}/v_{a}.csv"))]
    f=lambda k:np.array([float(x[k]) if x[k] not in("","null") else np.nan for x in r]); g=lambda k:np.array([float(x[k]) if x[k] not in("","null") else np.nan for x in v])
    d,i=cKDTree(np.c_[f("RA2000")*c,f("DEC2000")]).query(np.c_[g("ra")*c,g("dec")]); pt=(d*3600<.4)&(f("J_CLASS_STAR")[i]>.9); o={}
    for b,vb in(("Z","z"),("Y","y"),("J","j"),("H","h"),("KS","ks")):
        m=g(vb+"AperMag3"); e=f(b+"_MAG_APER_2")[i]; k=pt&(m>15.5)&(m<19.5)&(e>10)&(e<40)
        o[b]=[round(float(np.median((e-m)[k])),3),int(k.sum())] if k.sum()>20 else None
    out[lo]=o; print(lo,len(v),o)
json.dump(out,open(sys.argv[3],"w"),indent=1)

"""Cut the MPC Isolated Tracklet File to the field (no candidate is looked at here). usage: itf_field.py <itf.txt.gz> <out.csv>"""
import gzip,sys,datetime
from collections import Counter,defaultdict
n=0; T=defaultdict(list); years=Counter()
with gzip.open(sys.argv[1],"rt",encoding="latin-1") as f:
    for L in f:
        n+=1
        if len(L)<80 or L[14] in "sRrvx": continue
        try:
            h=float(L[32:34]); 
            if not (1<=h<=3): continue            # RA 15..60 deg
            sg=-1 if L[44]=="-" else 1; d=sg*(float(L[45:47])+float(L[48:50])/60+(float(L[51:56] or 0) if L[51:56].strip() else 0)/3600)
            if not -14<d<4: continue
            r=15*(h+float(L[35:37])/60+float(L[38:44])/3600)
            if not 26<r<46: continue
            y,m,dd=int(L[15:19]),int(L[20:22]),float(L[23:32]); mjd=(datetime.date(y,m,1)-datetime.date(1858,11,17)).days+dd-1
        except ValueError: continue
        T[(L[5:12],L[77:80])].append((mjd,r,d,L[65:70].strip(),L[70],L[77:80]))
print("lines",n,"tracklets in 26<RA<46, -14<Dec<4:",len(T))
with open(sys.argv[2],"w") as o:
    o.write("trk,mjd_utc,ra_deg,dec_deg,mag,band,code\n")
    for k,v in T.items():
        for x in sorted(v): o.write(",".join([k[0].strip(),"%.6f"%x[0],"%.7f"%x[1],"%.7f"%x[2],*x[3:]])+"\n")
import math
rec=Counter(); deep=Counter(); slow=Counter()
for k,v in T.items():
    v.sort(); y=int((v[0][0]-51544.5)/365.25+2000); m=[float(x[3]) for x in v if x[3]]; dt=(v[-1][0]-v[0][0])*24
    rec[y]+=1
    if m and sum(m)/len(m)>23: deep[(y,k[1])]+=1
    if dt>0.1 and dt<48:
        rt=3600*math.hypot((v[-1][1]-v[0][1])*math.cos(math.radians(v[0][2])),v[-1][2]-v[0][2])/dt
        if rt<6: slow[(y,k[1],"m>23" if m and sum(m)/len(m)>23 else "m<=23")]+=1
print("by year",sorted(rec.items())); print("deeper than 23, by year and site",deep.most_common(30)); print("slower than 6 arcsec/h",sorted(slow.items()))

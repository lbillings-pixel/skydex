"""Every slow, or longer than 0.5 d, tracklet since 2024 against every candidate by the nearest orbit sample; and the greatest speed of a bound object for the place-only hits."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); W=os.environ["MPC_WORK"]; import re,io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from gate_test import samples,earth,sky,move,detections,csv,np
D={i:d for i,d in detections().items() if i[6] in "SDK"}; T={}
for x in csv.DictReader(open(W+"/itf_field.csv")):
    if float(x["mjd_utc"])>=60310: T.setdefault((x["trk"],x["code"]),[]).append((float(x["mjd_utc"]),float(x["ra_deg"]),float(x["dec_deg"]),float(x["mag"] or "nan")))
L=[]
for k,v in T.items():
    v=np.array(sorted(v)); H=(v[-1,0]-v[0,0])*24
    if H<.48: continue
    r=np.hypot((v[-1,1]-v[0,1])*np.cos(np.radians(v[0,2])),v[-1,2]-v[0,2])*3600/H
    if r-1.4/H<5 or H>12: L.append((k,v,H,r))
print("tracklets tested",len(L)); L.sort(key=lambda x:x[1][0,0]); near={k:(9e9,) for k,*_ in L}; ids=[i for i in D if not i.startswith("R1400-P")]
hits=[re.match(r"\s+(\S+) (R1400-\S+) (\S+) \('(\S+)', '(\S+)'\)",l) for l in open(W+"/match_out.txt")]; fast=[]; SS={}
for i in ids:
    S=samples(D[i]); SS[i]=S; t0,st,w,_,_=S; cur=st; tc=t0
    for k,v,H,r in L[::-1]:
        cur=move(cur,v[0,0]-tc); tc=v[0,0]; o=earth(tc); a,b=sky(cur[:,:3]-o); c=np.cos(np.radians(v[0,2])); s=np.hypot((a-v[0,1])*c,b-v[0,2])*3600; q=int(s.argmin())
        if s[q]<near[k][0]: near[k]=(s[q],i,w[q]/w.max())
for k,v,H,r in L: print("  ",k,"mjd %.2f mag %.1f span %.1f h rate %.1f"%(v[0,0],np.nanmean(v[:,3]),H,r),"| nearest sample of any candidate %.0f arcsec (%s, weight %.1e)"%near[k])
for h in hits:
    if not h: continue
    i=h.group(2); v=np.array(sorted(T[(h.group(4),h.group(5))])); H=(v[-1,0]-v[0,0])*24; r=np.hypot((v[-1,1]-v[0,1])*np.cos(np.radians(v[0,2])),v[-1,2]-v[0,2])*3600/H
    t0,st,w,_,_=SS[i]; m=move(st,v[0,0]-t0); e=1/24; a,b=sky(m[:,:3]-earth(v[0,0])); a2,b2=sky(m[:,:3]+m[:,3:]*e-earth(v[0,0]+e)); mx=(np.hypot((a2-a)*np.cos(np.radians(b)),b2-b)*3600).max(); fast.append((r-1.4/H-mx,i,round(r,1),round(mx,1)))
fast.sort(); print("place-only hits",len(fast),"smallest margin (tracklet rate - 2 sigma - fastest allowed for the candidate), arcsec/h:",fast[:3])

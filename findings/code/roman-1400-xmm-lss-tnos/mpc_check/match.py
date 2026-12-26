import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); W=os.environ["MPC_WORK"]; from core import *
from scipy.stats import chi2 as X2
D=detections(); O={x["id"]:x for x in csv.DictReader(open(R+"objects.csv",encoding="utf-8"))}
G={i:("bright15" if x["set"]=="search" and not x["known"] and float(x["mag_median"])<25 else "other149" if x["set"]=="search" and not x["known"] else "known" if x["known"] else "strip50") for i,x in O.items() if x["group"] in("accepted","known")}
from collections import Counter; print(Counter(G.values()))
# A
print("== A orbits"); best={}
for f in ("Distant.txt","MPCORB.DAT.gz","DAILY.DAT"):
    N,E,X=elements(f"{W}/dl/{f}"); T0=61398.2; o=roman(T0); a,b=[],[]
    for q in range(0,len(E),200000):
        x,y,_=seen(E[q:q+200000],T0,o); a.append(x); b.append(y)
    a=np.concatenate(a); b=np.concatenate(b); k=np.where(np.hypot((a-35.65)*np.cos(np.radians(4.85)),b+4.85)<3.6)[0]; print(f,"orbits",len(E),"in 3.6 deg of the field centre",len(k))
    e=E[k]; nm=[N[q] for q in k]; h=[X[q] for q in k]
    if f!="DAILY.DAT": pass
    for i,g in G.items():
        d=D[i]; P=[seen(e,t,roman(t)) for t in (d[0,0],d[-1,0])]; c=np.cos(np.radians(d[0,2])); dt=(d[-1,0]-d[0,0])*24
        dx=np.array([(P[0][0]-d[0,1])*c*3600,(P[1][0]-d[-1,1])*c*3600]); dy=np.array([(P[0][1]-d[0,2])*3600,(P[1][1]-d[-1,2])*3600])
        off=np.hypot(dx.mean(0),dy.mean(0)); dr=np.hypot(dx[1]-dx[0],dy[1]-dy[0]); rx,ry=abs(dx[1]-dx[0])/dt,abs(dy[1]-dy[0])/dt; dist=P[0][2]
        lo,hi=float(O[i]["dist_lo_au"])*.9,float(O[i]["dist_hi_au"])*1.1
        for q in np.where((off<30)&(dr<1.5)|(off<900)&(rx<.15)&(ry<.15)&(dist>lo)&(dist<hi))[0]:
            print("  ","MATCH   " if off[q]<30 and dr[q]<1.5 else "possible",g,i,"mag",O[i]["mag_median"],"|",nm[q],"off %.1f drift %.2f arcsec, dist %.1f vs %s, H %.1f arc/obs %s %s epoch %d"%(off[q],dr[q],dist[q],O[i]["dist_best_au"],h[q][0],h[q][2],h[q][1],e[q,0]))
# B
print("== B isolated tracklets"); T={}
for x in csv.DictReader(open(W+"/itf_field.csv")):
    if float(x["mjd_utc"])>=60310: T.setdefault((x["trk"],x["code"]),[]).append((float(x["mjd_utc"]),float(x["ra_deg"]),float(x["dec_deg"]),float(x["mag"] or "nan")))
K=list(T); V=[np.array(sorted(T[k])) for k in K]; t1=np.array([v[0,0] for v in V]); sp=np.array([v[-1,0]-v[0,0] for v in V]); ra=np.array([v[0,1] for v in V]); de=np.array([v[0,2] for v in V]); cd=np.cos(np.radians(de)); mg=np.array([np.nanmean(v[:,3]) if np.isfinite(v[:,3]).any() else np.nan for v in V])
S=np.maximum(sp,1e-9)*24; vx=np.array([(v[-1,1]-v[0,1])*3600 for v in V])*cd/S; vy=np.array([(v[-1,2]-v[0,2])*3600 for v in V])/S; long=sp>0.02; er=np.where(long,.7/S,9e9); rate=np.hypot(vx,vy)
print("tracklets since 2024",len(K),"with a rate",long.sum(),"| rate allows < 5 arcsec/h (2 sigma):",(long&(rate-2*er<5)).sum(),"| those fainter than 22:",[(K[q],round(float(mg[q]),1),round(float(rate[q]),1)) for q in np.where(long&(rate-2*er<5)&(mg>22))[0]],"| single or very short:",(~long).sum(),Counter(K[q][1] for q in np.where(~long)[0]).most_common(6))
print("magnitudes of all since 2024: 10/50/90/100 per cent",np.nanpercentile(mg,[10,50,90,100]).round(1))
ti=np.array(sorted(set(np.floor(t1)))); Ea=lambda t:earth(t); shifts=[(0,0)]+[(x,y) for x,y in ((.5,0),(-.5,0),(0,.5),(0,-.5),(1,0),(-1,0),(0,1),(0,-1))]
Eo={n:earth(n+.5) for n in ti}; Ev={n:(earth(n+1.)-earth(n+0.)) for n in ti}; hit=Counter(); real=[]
for i,g in G.items():
    t0,st,w,c0,dof=samples(D[i]); cur=st; tc=t0
    for n in ti[::-1]:
        cur=move(cur,n+.5-tc); tc=n+.5
        r,dd=sky(cur[:,:3]-Eo[n]); r2,d2=sky(cur[:,:3]+cur[:,3:]*.5-Eo[n]-Ev[n]*.5); mr,md=(w*r).sum(),(w*dd).sum(); c=np.cos(np.radians(md))
        for q in np.where(np.floor(t1)==n)[0]:
            f=t1[q]-tc; Z=np.c_[(r+(r2-r)*2*f-mr)*c*3600,(dd+(d2-dd)*2*f-md)*3600,(r2-r)*2*c*3600/24,(d2-dd)*2*3600/24]; m=(w[:,None]*Z).sum(0); C=np.cov(Z.T,aweights=w)+np.diag([.25,.25,er[q]**2,er[q]**2])
            for z,(sx,sy) in enumerate(shifts):
                u=np.array([(ra[q]+sx-mr)*c*3600,(de[q]+sy-md)*3600,vx[q],vy[q]])-m; nd=4 if long[q] else 2; x2=u[:nd]@np.linalg.solve(C[:nd,:nd],u[:nd])
                if x2<X2.ppf(.999,nd):
                    hit[(g,z>0,nd)]+=1
                    if z==0: real.append((g,i,O[i]["mag_median"],K[q],"mjd %.2f"%t1[q],"mag %.1f"%mg[q],"n=%d"%len(V[q]),"nd=%d chi2 %.1f"%(nd,x2),"sigma %.0f arcsec"%np.sqrt(C[0,0]+C[1,1])))
print("hits (group, shifted?, numbers used):",dict(hit),"; shifted = sum of 8"); [print("  ",*x) for x in real]

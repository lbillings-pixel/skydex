"""Second step of rule B: one bound two-body orbit through the Roman detections and all points of the tracklet. Control: made-up tracklets of the known objects."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); W=os.environ["MPC_WORK"]; import re; from core import *
from scipy.optimize import least_squares
D=detections(); T={}
for x in csv.DictReader(open(W+"/itf_field.csv")): T.setdefault((x["trk"],x["code"]),[]).append((float(x["mjd_utc"]),float(x["ra_deg"]),float(x["dec_deg"])))
def refit(d,k,se):
    """d Roman detections, k tracklet rows (mjd,ra,dec); returns chi2, dof, chi2 of the tracklet alone, bound?"""
    t0,st,w,c0,dof=samples(d); k=np.array(k); k=k[np.argsort(k[:,0])]; ob=earth(k[:,0]); cd=np.cos(np.radians(k[0,2])); tm=k[:,0].mean(); om=earth(tm)
    a,b=sky(move(st,tm-t0)[:,:3]-om); j=np.argsort(np.hypot((a-k[:,1].mean())*cd,b-k[:,2].mean())*3600+0*w)[:4]; rom=roman(d[:,0]); sr=np.hypot(d[:,3],.009); scale=np.array([1e-3]*3+[1e-6]*3)
    def res(p,s0):
        s=(s0+p*scale)[None]; m=move(s,tm-t0); o=[]
        for q in range(len(d)):
            x,y=sky(s[:,:3]+s[:,3:]*(d[q,0]-t0)-.5*GM*s[:,:3]/np.linalg.norm(s[0,:3])**3*(d[q,0]-t0)**2-rom[q]); o+=[(x[0]-d[q,1])*3600*np.cos(np.radians(d[q,2]))/sr[q],(y[0]-d[q,2])*3600/sr[q]]
        for q in range(len(k)):
            x,y=sky(m[:,:3]+m[:,3:]*(k[q,0]-tm)-ob[q]); o+=[(x[0]-k[q,1])*3600*cd/se,(y[0]-k[q,2])*3600/se]
        e=(s[0,3:]@s[0,3:])/(2*GM/np.linalg.norm(s[0,:3])); o.append(100*max(e-1,0)); return np.array(o)
    best=min((least_squares(res,np.zeros(6),args=(st[q],),x_scale="jac",max_nfev=60) for q in j),key=lambda r:r.cost); f=best.fun
    return 2*best.cost,len(f)-1-6,(f[2*len(d):-1]**2).sum()
print("CONTROL: made-up tracklets (4 points in 20 min, 0.4 arcsec errors) at real tracklet dates"); N,E,X=elements(W+"/dl/Distant.txt"); g=np.random.default_rng(1)
for n,i in (("2015 TP362","R1400-K006"),("2017 RZ137","R1400-K007"),("2025 VG39","R1400-K004")):
    e=E[[q for q,x in enumerate(N) if x.endswith(n)][:1]]
    for t in (60566.3,60616.3,60951.4,60968.3):
        k=[]
        for u in np.linspace(0,.014,4):
            o=earth(t+u); a,b,_=seen(e,t+u,o); k.append((t+u,a[0]+g.normal(0,.4)/3600,b[0]+g.normal(0,.4)/3600))
        c,f,ct=refit(D[i],k,.7); print("  ",n,t,"chi2/dof %.2f (tracklet part %.1f)"%(c/f,ct),"ACCEPTED" if c/f<2 else "rejected",flush=True)
print("REAL HITS"); H=[re.match(r"\s+(\S+) (R1400-\S+) (\S+) \('(\S+)', '(\S+)'\)",l) for l in open(W+"/match_out.txt")]; H=[h.groups() for h in H if h]; out=[]
for gname,i,m,tr,code in H:
    k=np.array(sorted(T[(tr,code)])); S=max(k[-1,0]-k[0,0],1e-6)*24; r=np.hypot((k[-1,1]-k[0,1])*np.cos(np.radians(k[0,2])),k[-1,2]-k[0,2])*3600/S
    c,f,ct=refit(D[i],k,.7); out.append((c/f,gname,i,m,tr,code,round(k[0,0],2),"span %.0f min rate %.1f arcsec/h"%(S*60,r),"tracklet chi2 %.0f"%ct))
out.sort(key=lambda x:x[0]); print(len(out),"hits; accepted (<2):",sum(x[0]<2 for x in out)); [print("   %.2f"%x[0],*x[1:]) for x in out[:12]]; print("  slowest tracklet among the hits:",min(float(x[7].split("rate ")[1].split()[0]) for x in out),"arcsec/h")

"""Does match.py's first gate let real distant objects through? Then the slow tracklets against every candidate by nearest orbit sample."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); W=os.environ["MPC_WORK"]; from core import *
from scipy.stats import chi2 as X2
D=detections(); N,E,X=elements(W+"/dl/Distant.txt"); g=np.random.default_rng(2)
def gate(i,k,S=None):
    """the gate of match.py for one tracklet k (mjd,ra,dec rows)"""
    t0,st,w,_,_=S or samples(D[i]); n=np.floor(k[0,0]); tc=n+.5; cur=move(st,tc-t0); E0=earth(tc); dE=earth(n+1.)-earth(n+0.)
    r,dd=sky(cur[:,:3]-E0); r2,d2=sky(cur[:,:3]+cur[:,3:]*.5-E0-dE*.5); mr,md=(w*r).sum(),(w*dd).sum(); c=np.cos(np.radians(md)); f=k[0,0]-tc; sp=k[-1,0]-k[0,0]; H=max(sp,1e-9)*24; er=.7/H if sp>.02 else 9e9
    Z=np.c_[(r+(r2-r)*2*f-mr)*c*3600,(dd+(d2-dd)*2*f-md)*3600,(r2-r)*2*c*3600/24,(d2-dd)*2*3600/24]; m=(w[:,None]*Z).sum(0); C=np.cov(Z.T,aweights=w)+np.diag([.25,.25,er**2,er**2])
    u=np.array([(k[0,1]-mr)*c*3600,(k[0,2]-md)*3600,(k[-1,1]-k[0,1])*3600*c/H,(k[-1,2]-k[0,2])*3600/H])-m; nd=4 if sp>.02 else 2
    return u[:nd]@np.linalg.solve(C[:nd,:nd],u[:nd]),X2.ppf(.999,nd),np.hypot(Z[:,0]-u[0]-m[0],Z[:,1]-u[1]-m[1]).min()
print("GATE CONTROL, made-up tracklets; passed/total over dates 2024-09 to 2026-12, 5 noise draws each")
for n,i in (("2015 TP362","R1400-K006"),("2017 RZ137","R1400-K007"),("2025 VG39","R1400-K004")):
    e=E[[q for q,x in enumerate(N) if x.endswith(n)][:1]]; S=samples(D[i])
    for span in (20/1440,1/24,1.,2.):
        ok=[];worst=[]
        for t in (60350.2,60566.3,60616.3,60700.2,60951.4,60968.3,61050.2,61250.4,61320.3,61380.2):
            for _ in range(5):
                k=[]
                for u in (0,span/2,span):
                    a,b,_d=seen(e,t+u,earth(t+u)); k.append((t+u,a[0]+g.normal(0,.35)/3600,b[0]+g.normal(0,.35)/3600))
                c,l,near=gate(i,np.array(k),S); ok.append(c<l); worst.append((round(c,1),t))
        print("  ",n,"span %.2f d: %d/%d"%(span,sum(ok),len(ok)),"worst chi2",max(worst),"limit %.1f"%l,"failing dates",sorted({x[1] for x,o in zip(worst,ok) if not o}),flush=True)

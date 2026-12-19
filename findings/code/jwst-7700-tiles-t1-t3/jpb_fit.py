"""Predict JPB objects (state vectors of DOI 10.11570/26.0008) at the GO 7700 epochs; joint-fit each against the 7 objects.
argv: full_dir positions.json . Barycentric two-body (GM sun+planets), light time iterated, JWST from Horizons."""
import sys, json, re, numpy as np
from astropy.io import fits
from scipy.optimize import least_squares
F, PJ, EPH, OUT = sys.argv[1:5]; GM = 2.9591220828559e-4*(1+1.34089e-3); C = 173.1446327
TREF = 59974.0; TT = 69.184/86400
def kep(x, v, dt):  # universal variable propagation
    r0 = np.linalg.norm(x); a = 2/r0 - v@v/GM; s = np.sqrt(GM)*dt/r0; rv = x@v/np.sqrt(GM)
    for _ in range(60):
        z = a*s*s
        if z > 1e-9: q=np.sqrt(z); c=(1-np.cos(q))/z; S=(q-np.sin(q))/q**3
        elif z < -1e-9: q=np.sqrt(-z); c=(np.cosh(q)-1)/-z; S=(np.sinh(q)-q)/q**3
        else: c=.5-z/24; S=1/6-z/120
        f=rv*s*s*c+(1-r0*a)*s**3*S+r0*s-np.sqrt(GM)*dt; fp=rv*s*(1-z*S)+(1-r0*a)*s*s*c+r0; d=f/fp; s-=d
        if abs(d)<1e-13: break
    z=a*s*s
    if z > 1e-9: q=np.sqrt(z); c=(1-np.cos(q))/z; S=(q-np.sin(q))/q**3
    elif z < -1e-9: q=np.sqrt(-z); c=(np.cosh(q)-1)/-z; S=(np.sinh(q)-q)/q**3
    else: c=.5-z/24; S=1/6-z/120
    return x*(1-s*s/r0*c)+v*(dt-s**3*S/np.sqrt(GM))
def see(xv, t, ob, lt=True):
    tau=0
    for _ in range(4 if lt else 1):
        d=kep(xv[:3],xv[3:],t-TREF-tau)-ob; tau=np.linalg.norm(d)/C if lt else 0
    return np.degrees(np.arctan2(d[1],d[0]))%360, np.degrees(np.arcsin(d[2]/np.linalg.norm(d)))
def uv(ra, de, r0=209.4, d0=-10.87):
    a,d,a0,d0=map(np.radians,(ra,de,r0,d0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    return np.array([np.cos(d)*np.sin(a-a0)/c,(np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c])*206264.806
E=json.load(open(EPH)); ET=np.array([np.mean(E["expmid"][16*k:16*k+16]) for k in range(3)])+TT; OB=np.array([np.mean(E["xyz_au"][16*k:16*k+16],axis=0) for k in range(3)])
obj=json.load(open(PJ)); T=fits.open(F+"/jpb/jwstpb_triplets.fits")[1].data
def vrmax(xv): 
    r=np.linalg.norm(xv[:3]); vp2=xv[3:]@xv[3:]; return np.sqrt(max(0,2*GM/r-vp2))
def sep(a,b): return np.hypot((a[0]-b[0])*np.cos(np.radians(b[1])),a[1]-b[1])*3600
out={}
def scan(nm,xv,mag):
    u=xv[:3]/np.linalg.norm(xv[:3]); vm=vrmax(xv); g=np.linspace(-1,1,401)*vm
    tr=np.array([[see(np.r_[xv[:3],xv[3:]+w*u],ET[k],OB[k]) for k in range(4)] for w in g]); m=200
    ecc=[]; 
    best=[]
    for o in obj:
        ks=[int(np.argmin(abs(ET[:3]-TT-t))) for t in o['mjd_utc']]
        s=np.array([max(sep(tr[i,k],(o['ra'][j],o['dec'][j])) for j,k in enumerate(ks)) for i in range(len(g))]); i=s.argmin(); best.append((o['id'],round(s[i],1),round(g[i]/vm,2),round(s[m],1)))
    best.sort(key=lambda b:b[1])
    print(f"{nm} m={mag:.2f} r={np.linalg.norm(xv[:3]):.1f} vr=0 pos:",*[f"{tr[m,k,0]:.5f},{tr[m,k,1]:.5f}" for k in range(4)],f"| +-0.1vesc shift {sep(tr[180,0],tr[m,0]):.0f}/{sep(tr[220,0],tr[m,0]):.0f} arcsec | nearest (id, max sep over epochs, vr/vmax, sep at vr=0):",best[:2]); out[nm]=dict(mag=float(mag),pos=tr[m].tolist(),near=[[b[0],float(b[1]),float(b[2]),float(b[3])] for b in best])
# general joint fit: tracks (pairs, singlets and triplets) + our positions
D=fits.open(F+"/jpb/jwstpb_tracks.fits")[1].data; tn={}
for r in D: tn.setdefault(str(r['orbit']),[]).append(r)
def tres(xv,r):
    tO=np.array(r['tObs']); xO=np.array(r['xvObs']).reshape(6,6); t0=r['tdb0']; i,j=0,5; tb=tO if tO[0]>1000 else tO+TREF
    p=[uv(*see(xv,tb[q],xO[q,:3])) for q in (i,j)]; rt=(p[1]-p[0])/(tb[j]-tb[i]); pm=p[0]+rt*(t0-tb[i]); c=np.sqrt(np.diag(np.array(r['uvcov']).reshape(4,4)))
    return np.r_[(pm-r['uv'])/np.hypot(c[:2],.02),(rt-r['rate'])/np.hypot(c[2:],.05)]
def basis(ra,de): 
    a,d=np.radians((ra,de)); return np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]),np.array([-np.sin(a),np.cos(a),0]),np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
def tosky(r): 
    u,v=np.array(r['uv'])/206264.806; n,e,q=basis(209.4,-10.87); w=n+u*e+v*q; return np.linalg.norm(w),w/np.linalg.norm(w)
print("\njoint fits: 6-parameter bound orbit to every JPB track and every object; chi2 (ours 0.1 arcsec)")
def job(nm):
    rs=tn[nm]; res=[]
    r=rs[0]; _,w=tosky(r); o0=np.array(r['xvObs']).reshape(6,6)[2]; t0=r['tdb0']; n,e,q=basis(np.degrees(np.arctan2(w[1],w[0])),np.degrees(np.arcsin(w[2]))); rate=np.array(r['rate'])/206264.806
    for o in obj:
        ks=[int(np.argmin(abs(ET[:3]-TT-t))) for t in o['mjd_utc']]; best=None
        for d0 in (o['dist_au_approx'],30,38,50,75):
            def st(p): 
                d=p[0]*10; x=o0[:3]+d*(n+(p[1]*e+p[2]*q)/206264.806); ur=x/np.linalg.norm(x); v=np.array(p[3]*e+p[4]*q)*1e-3+p[5]*1e-3*ur; return np.r_[x,v]
            v=o0[3:]+d0*(rate[0]*e+rate[1]*q); v=v-(v@n)*n
            p0=[d0/10,0,0,v@e*1e3,v@q*1e3,0]
            def f(p):
                xv=st(p); E=xv[3:]@xv[3:]*np.linalg.norm(xv[:3])/(2*GM)
                # state is at t0: shift times so TREF -> t0
                sh=TREF-t0; rr=[]
                for tr in rs:
                    tt=np.array(tr['tObs']); tb=(tt if tt[0]>1000 else tt+TREF)+sh; xO=np.array(tr['xvObs']).reshape(6,6); a=uv(*see(xv,tb[0],xO[0,:3])); b=uv(*see(xv,tb[5],xO[5,:3])); rt=(b-a)/(tb[5]-tb[0]); pm=a+rt*(tr['tdb0']+sh-tb[0]); c=np.sqrt(np.diag(np.array(tr['uvcov']).reshape(4,4))); rr+=[*((pm-tr['uv'])/np.hypot(c[:2],.02)),*((rt-tr['rate'])/np.hypot(c[2:],.05))]
                for j,k in enumerate(ks):
                    s=see(xv,ET[k]+sh,OB[k]); rr+=[(s[0]-o['ra'][j])*np.cos(np.radians(s[1]))*36000,(s[1]-o['dec'][j])*36000]
                return np.array(rr+[max(0,E-1)*1e3])
            try: s=least_squares(f,p0,x_scale=[.1,.1,.1,.01,.01,.1],bounds=([.5,-99,-99,-20,-20,-5],[40,99,99,20,20,5]),max_nfev=60)
            except Exception as ex: continue
            if best is None or 2*s.cost<best[0]:
                xv=st(s.x); a=1/(2/np.linalg.norm(xv[:3])-xv[3:]@xv[3:]/GM); h=np.cross(xv[:3],xv[3:]); ec=np.sqrt(max(0,1-h@h/GM/a)); ex=np.array([0,-np.sin(np.radians(23.4393)),np.cos(np.radians(23.4393))]); best=(2*s.cost,len(s.fun)-7,a,ec,np.degrees(np.arccos(h@ex/np.linalg.norm(h))),s.x[0]*10)
        res.append((nm,o['id'],float(np.mean([x['mag'] for x in rs])),float(np.mean(o['mag'])),best))
    return res
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(5) as ex: res=sum(ex.map(job,sorted(tn)),[])
    res.sort(key=lambda z:z[4][0]/z[4][1])
    for z in res[:25]: print(f"{z[0]} {z[1]} mJPB {z[2]:.2f} mobj {z[3]:.2f} chi2 {z[4][0]:.1f} dof {z[4][1]} a {z[4][2]:.1f} e {z[4][3]:.3f} i {z[4][4]:.2f} d {z[4][5]:.2f}")
    json.dump([[*z[:4],list(map(float,z[4]))] for z in res],open(OUT,"w"),indent=1)

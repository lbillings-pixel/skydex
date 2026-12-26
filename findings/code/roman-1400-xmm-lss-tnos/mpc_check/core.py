"""Two-body tools: MPC elements to sky places from Roman or the geocentre; orbit samples from a candidate's Roman detections."""
import csv,gzip,numpy as np
from scipy.interpolate import CubicSpline
GM=0.01720209895**2; ARC=206264.80624709636; TT=69.184/86400; EPS=np.radians(84381.448/3600)
import os; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; R=HERE+"../"   # tables of the entry
_o=np.loadtxt(HERE+"roman_xyz.csv",delimiter=",",skiprows=1); _S=CubicSpline(_o[:,0]-2400000.5,_o[:,1:4])
roman=lambda mjd:_S(np.asarray(mjd)+TT)                    # heliocentric equatorial, au
def earth(mjd):
    from astropy.coordinates import get_body_barycentric; from astropy.time import Time
    t=Time(np.asarray(mjd,float),format="mjd",scale="utc"); return (get_body_barycentric("earth",t)-get_body_barycentric("sun",t)).xyz.to_value("au").T
def sky(p): return np.degrees(np.arctan2(p[...,1],p[...,0]))%360,np.degrees(np.arcsin(p[...,2]/np.linalg.norm(p,axis=-1)))
def pk(c): return int(c) if c.isdigit() else ord(c)-55
def epoch(s):
    import datetime
    return (datetime.date(pk(s[0])*100+int(s[1:3]),pk(s[3]),pk(s[4]))-datetime.date(1858,11,17)).days
def elements(path):
    op=gzip.open if path.endswith("gz") else open; N=[];E=[];X=[]
    with op(path,"rt",encoding="latin-1") as f:
        for L in f:
            try: e=(epoch(L[20:25]),*(float(L[a:b]) for a,b in ((26,35),(37,46),(48,57),(59,68),(70,79),(92,103))))
            except (ValueError,IndexError,KeyError): continue
            H=L[8:13].strip(); N.append(L[166:194].strip() or L[:7].strip()); E.append(e); X.append((float(H) if H else np.nan,L[117:122].strip(),L[127:136].strip()))
    return N,np.array(E,float),X
def helio(E,mjd):
    """heliocentric equatorial place (au) of elements E (epoch,M,peri,node,inc,e,a) at mjd (TT)"""
    ep,M,w,O,i,e,a=E.T; M=np.radians(M)+np.sqrt(GM/a**3)*(mjd-ep); M=(M+np.pi)%(2*np.pi)-np.pi; u=M+e*np.sin(M)
    for _ in range(60): u=u-np.clip((u-e*np.sin(u)-M)/(1-e*np.cos(u)),-1,1)
    x=a*(np.cos(u)-e); y=a*np.sqrt(np.maximum(1-e*e,0))*np.sin(u); w,O,i=np.radians(w),np.radians(O),np.radians(i)
    cw,sw,cO,sO,ci,si=np.cos(w),np.sin(w),np.cos(O),np.sin(O),np.cos(i),np.sin(i)
    X=(cw*cO-sw*sO*ci)*x+(-sw*cO-cw*sO*ci)*y; Y=(cw*sO+sw*cO*ci)*x+(-sw*sO+cw*cO*ci)*y; Z=sw*si*x+cw*si*y
    return np.c_[X,Y*np.cos(EPS)-Z*np.sin(EPS),Y*np.sin(EPS)+Z*np.cos(EPS)]
def seen(E,mjd,obs):
    p=helio(E,mjd+TT)-obs; p=helio(E,mjd+TT-np.linalg.norm(p,axis=1)*0.0057755183*1.0)-obs if len(E)<5000 else p
    return (*sky(p),np.linalg.norm(p,axis=1))
def detections():
    D={}
    for x in csv.DictReader(open(R+"detections.csv",encoding="utf-8")): D.setdefault(x["id"],[]).append((float(x["mjd_utc_mid"]),float(x["ra_deg"]),float(x["dec_deg"]),float(x["err_mas"])/1000))
    return {k:np.array(v) for k,v in D.items()}
def samples(d,ng=160,nr=41,floor=0.009):
    """grid over 1/distance and radial speed; the four other numbers by weighted least squares; bound orbits only.
    returns tref, state vectors, weights, best chi2, dof"""
    t0=d[:,0].mean(); t=d[:,0]-t0; a0,d0=np.radians(d[0,1]),np.radians(d[0,2]); ca,sa,cd,sd=np.cos(a0),np.sin(a0),np.cos(d0),np.sin(d0)
    l=np.array([cd*ca,cd*sa,sd]); ea=np.array([-sa,ca,0]); ed=np.array([-sd*ca,-sd*sa,cd]); O0=roman(t0); O=roman(d[:,0])-O0
    a,b=np.radians(d[:,1]),np.radians(d[:,2]); v=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]; tx,ty=(v@ea)/(v@l),(v@ed)/(v@l); s=np.hypot(d[:,3],floor)/ARC
    def scan(G,nr):
        A=np.c_[np.ones_like(t),t]/s[:,None]; P=np.linalg.pinv(A); st=[];c2=[]
        for g in G:
            r=O0+l/g; vm=np.sqrt(2*GM/np.linalg.norm(r))
            for vr in np.linspace(-1,1,nr)*vm:
                z=1+g*vr*t-g*(O@l); X=tx*z+g*(O@ea); Y=ty*z+g*(O@ed); p=P@(X/s); q=P@(Y/s); c=(((A@p-X/s)/z)**2).sum()+(((A@q-Y/s)/z)**2).sum()
                V=(p[1]*ea+q[1]*ed)/g+vr*l
                if V@V>vm*vm: continue
                st.append(np.r_[O0+(l+p[0]*ea+q[0]*ed)/g,V]); c2.append((c,g))
        return np.array(st),np.array(c2)
    st,c=scan(1/np.geomspace(6,400,120),7); k=c[:,0]<c[:,0].min()+12; lo,hi=c[k,1].min()*.97,c[k,1].max()*1.03
    st,c=scan(np.linspace(lo,hi,ng),nr); w=np.exp(-.5*(c[:,0]-c[:,0].min())); k=w>1e-4
    return t0,st[k],w[k]/w[k].sum(),c[:,0].min(),2*len(t)-5
def move(st,dt,h=5.0):
    """two-body motion of state vectors over dt days (leapfrog)"""
    n=max(int(abs(dt)/h)+1,1); k=dt/n; r=st[:,:3].copy(); v=st[:,3:].copy(); acc=lambda r:-GM*r/np.linalg.norm(r,axis=1)[:,None]**3
    A=acc(r)
    for _ in range(n): v+=.5*k*A; r+=k*v; A=acc(r); v+=.5*k*A
    return np.c_[r,v]

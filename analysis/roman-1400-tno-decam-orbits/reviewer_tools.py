"""Red team's own ephemeris and reader (independent of orbit.py/search.py)."""
import json, numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
K2=0.01720209895**2; C=173.14463267424034; AS=206264.80624709636; TT=69.184/86400; T0=61400.0
GM=dict(sun=K2*(1+1/6023600+1/408523.71+1/328900.56+1/3098708),jupiter=K2/1047.3486,saturn=K2/3497.898,uranus=K2/22902.98,neptune=K2/19412.24)
class Eph:
    def __init__(s,d):
        s.f={}
        for n in ('earth',*GM):
            z=np.loadtxt(Path(d)/f'{n}.csv',delimiter=',',skiprows=1); s.f[n]=CubicHermiteSpline(z[:,0]-2400000.5,z[:,1:4],z[:,4:7]); s.lo,s.hi=z[0,0]-2400000.5,z[-1,0]-2400000.5
    def ctio(s,utc):
        from astropy.coordinates import EarthLocation; from astropy.time import Time; from astropy.utils import iers; import astropy.units as u
        iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
        utc=np.asarray(utc,float); g=EarthLocation.from_geodetic(-70.80649*u.deg,-30.16967*u.deg,2215*u.m).get_gcrs_posvel(Time(utc,format='mjd',scale='utc'))[0].xyz.to_value(u.au).T
        return s.f['earth'](utc+TT)+g
def state(p,B):
    p=np.asarray(p,float); B=np.asarray(B); return (np.array([p[0],p[1],1.])/p[2])@B,(p[3:]/p[2])@B
def orbit(E,x,v,t0,utc,obs):
    """ra, dec (deg) at times; dense DOP853 both ways, light time iterated"""
    utc=np.asarray(utc,float); td=utc+TT
    def f(t,y):
        a=np.zeros(3)
        for n,m in GM.items(): d=E.f[n](t)-y[:3]; a+=m*d/np.dot(d,d)**1.5
        return np.r_[y[3:],a]
    y0=np.r_[x,v]; lo,hi=min(td.min()-1.5,t0-1),max(td.max()+1,t0+1)
    A=solve_ivp(f,(t0,lo),y0,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True).sol; Bb=solve_ivp(f,(t0,hi),y0,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True).sol
    pos=lambda t: np.where((t<t0)[:,None],A(np.minimum(t,t0)).T[:,:3],Bb(np.maximum(t,t0)).T[:,:3]); lt=np.zeros(len(td))
    for _ in range(4): d=pos(td-lt)-obs; lt=np.linalg.norm(d,axis=1)/C
    return np.degrees(np.arctan2(d[:,1],d[:,0]))%360,np.degrees(np.arcsin(d[:,2]/np.linalg.norm(d,axis=1)))
def elements(x,v):
    M=sum(GM.values()); r=np.linalg.norm(x); a=1/(2/r-v@v/M); h=np.cross(x,v); e=np.cross(v,h)/M-x/r; ec=np.linalg.norm(e); ob=np.radians(84381.448/3600)
    R=np.array([[1,0,0],[0,np.cos(ob),np.sin(ob)],[0,-np.sin(ob),np.cos(ob)]]); h,ev,xx=R@h,R@e,R@x; H=np.linalg.norm(h); i=np.degrees(np.arccos(h[2]/H)); n=np.array([-h[1],h[0],0]); node=np.degrees(np.arctan2(n[1],n[0]))%360
    w=np.degrees(np.arccos(np.clip(n@ev/np.linalg.norm(n)/ec,-1,1))); w=360-w if ev[2]<0 else w; nu=np.degrees(np.arccos(np.clip(ev@xx/ec/r,-1,1))); nu=360-nu if (x@v)<0 else nu
    return dict(a=a,e=ec,i=i,node=node,peri=w,nu=nu,q=a*(1-ec),r=r)
def poly(x,y): return np.stack([np.ones_like(x),x,y,x*x,x*y,y*y,x**3,x*x*y,x*y*y,y**3],-1)
def pix(c0,cf,ra,de):
    ex=(ra-c0[0])*np.cos(np.radians(c0[1]))*3.6; ey=(de-c0[1])*3.6; return poly(ex,ey)@cf
class Maps:
    """stored S/N maps of one object and season"""
    def __init__(s,D,oid,y):
        D=Path(D); m=json.load(open(D/'maps'/f'{oid}_{y}.json')); s.b=np.load(D/'maps'/f'{oid}_{y}.npy',mmap_mode='r'); s.keys=[tuple(k) for k in m['keys']]; s.at=m['at']; s.ok=m['ok']; s.a=np.array(m['a'])
        P={}
        for f in (f'plan{y}.json',f'plan{y}_sky.json',):
            if (D/f).exists():
                q=json.load(open(D/f)); it=q.values() if isinstance(q,dict) else [q]
                for v in it:
                    for r in v: P[(r['md5'],r['hdu'])]=r
        s.rows=[]
        for j,k in enumerate(s.keys):
            z=np.load(D/f'red{y}'/f'{k[0]}_{k[1]}.npz'); r=P[k]; s.rows.append(dict(utc=r['utc'],filt=r['filt'],c0=z['c0'],cf=z['cf'],sig=float(z['sig']),fwhm=float(z['fwhm']),scat=float(z['scat'])))
        s.utc=np.array([r['utc'] for r in s.rows]); s.filt=np.array([r['filt'] for r in s.rows]); s.night=(s.utc-.2).astype(int)
def bil(m,x,y):
    ny,nx=m.shape
    if not(1<x<nx-3 and 1<y<ny-3): return np.nan
    i,j=int(x),int(y); fx,fy=x-i,y-j; c=np.asarray(m[j:j+2,i:i+2],float); return c[0,0]*(1-fx)*(1-fy)+c[0,1]*fx*(1-fy)+c[1,0]*(1-fx)*fy+c[1,1]*fx*fy

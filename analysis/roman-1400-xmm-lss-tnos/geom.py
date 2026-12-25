import json,sys,re,numpy as np,collections
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel,SkyCoord
import astropy.units as u
A=[r for r in json.load(open(sys.argv[1])) if r["program"]==1400 and r["pass"] in(61,62,72) and r["detector"]]
P=[]
for r in A:
    v=np.array(re.findall(r"-?\d+\.\d+",r["s_region"]),float).reshape(-1,2); P.append(v)
P=np.array(P); T=Time([r["exposure_start_time"][:23] for r in A]).mjd; T0=T.min()
key=np.array([f'{r["pass"]}{r["optical_element"]}' for r in A])
rng=np.random.default_rng(1); n=20000
ra=rng.uniform(33.9,37.4,n); de=rng.uniform(-6.75,-2.95,n)
cov={k:np.zeros(n,int) for k in sorted(set(key))}; first={k:np.full(n,np.nan) for k in cov}; span={k:np.zeros(n) for k in cov}
for p,t,k in zip(P,T,key):
    c=p.mean(0); m=np.where((abs(ra-c[0])<.12)&(abs(de-c[1])<.12))[0]
    s=[ (p[(i+1)%4,0]-p[i,0])*(de[m]-p[i,1])-(p[(i+1)%4,1]-p[i,1])*(ra[m]-p[i,0]) for i in range(4)]
    s=np.array(s); q=m[(s>0).all(0)|(s<0).all(0)]
    cov[k][q]+=1; f=first[k][q]; first[k][q]=np.where(np.isnan(f),t,f); span[k][q]=np.maximum(span[k][q],abs(t-first[k][q]))
A0=3.5*3.8*np.cos(np.radians(4.85))
for k in cov: print(k,"area %.2f"%((cov[k]>0).mean()*A0),"n exp hist",np.bincount(cov[k])[:9],"span min median %.1f max %.1f"%(np.median(span[k][cov[k]>1])*1440,span[k].max()*1440),"start day %.2f-%.2f"%(np.nanmin(first[k])-T0,np.nanmax(first[k])-T0))
ks=[k for k in cov]
both=lambda a,b:(cov[a]>=2)&(cov[b]>=2)
a=(cov["61F087"]>=2)&(cov["61F146"]>=2)&(cov["62F087"]>=2)&(cov["62F146"]>=2); print("area >=2 exp in all four of 61/62: %.2f"%(a.mean()*A0),"plus 72F129 %.2f"%((a&(cov["72F129"]>=2)).mean()*A0))
d=lambda x,y:np.nanpercentile((first[y]-first[x])*24,[1,50,99]).round(2)
print("gaps h 61F087-61F146",d("61F087","61F146"),"61F146-62F087",d("61F146","62F087"),"62F087-62F146",d("62F087","62F146"),"62F146-72F129",d("62F146","72F129"),"72F129-72F106",d("72F129","72F106"))
# rates: observer near L2 (Earth position * 1.01), circular orbits
t=Time(T0+1.2,format="mjd"); e,ve=get_body_barycentric_posvel("earth",t); s,vs=get_body_barycentric_posvel("sun",t)
E=(e-s).xyz.to_value(u.au)*1.01; V=(ve-vs).xyz.to_value(u.au/u.d)*1.01
c=SkyCoord(35.65*u.deg,-4.85*u.deg); L=c.cartesian.xyz.value; aa=np.radians(35.65); dd=np.radians(-4.85)
ea=np.array([-np.sin(aa),np.cos(aa),0]); ed=np.array([-np.sin(dd)*np.cos(aa),-np.sin(dd)*np.sin(aa),np.cos(dd)])
print("ecl lat",c.barycentrictrueecliptic.lat.deg,"elong",np.degrees(np.arccos(-L@E/np.linalg.norm(E))))
eps=np.radians(23.4393); zecl=np.array([0,-np.sin(eps),np.cos(eps)])
for R in (5,10,20,30,40,50,80,150,300,1000):
    b=L@E; D=-b+np.sqrt(b*b-(E@E-R*R)); r=E+D*L; rh=r/R; h=np.cross(rh,np.cross(zecl,rh)); 
    x=np.cross(zecl,rh); x/=np.linalg.norm(x); y=np.cross(rh,x); out=[]
    for ang in np.radians(np.arange(0,360,10)):
        vv=0.01720209895/np.sqrt(R)*(np.cos(ang)*x+np.sin(ang)*y); w=(vv-V)/D; out.append(((w@ea),(w@ed)))
    o=np.degrees(np.array(out))*3600/24; print(R,"D %.1f"%D,"refl dRA %.2f dDec %.2f"%tuple(np.degrees([(-V/D)@ea,(-V/D)@ed])*150),'"/h; all-orbit rate %.2f-%.2f'%(np.hypot(*o.T).min(),np.hypot(*o.T).max()))

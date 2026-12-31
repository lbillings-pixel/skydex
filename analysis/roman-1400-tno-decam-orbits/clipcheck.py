"""Note A28: score of our orbit and of the main page's orbit in the same maps, with our limits per exposure (4) and per night (5) and without them. Written by the red team of 30 December.
usage: clipcheck.py <data dir> <results dir> <id> [...]   -> clipcheck.json"""
import sys,json,csv,numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent)); import reviewer_tools as rt
out={}
D,R=Path(sys.argv[1]),Path(sys.argv[2]); E=rt.Eph(D/'ref'); his={('R1400-'+r['label']):r for r in csv.DictReader(open(D/'parent'/'orbits.csv'))}; Q={z['id']:z for z in json.load(open(D/'step1.json'))['objects']}
def comb(n,s,a,c1,c2):
    num=den=0
    for q in np.unique(n): k=n==q; b=(a[k]**2).sum(); z=np.clip((np.clip(s[k],-c1,c1)*a[k]).sum()/np.sqrt(b),-c2,c2); num+=z*np.sqrt(b); den+=b
    return num/np.sqrt(den)
for oid in sys.argv[3:]:
    F=json.load(open(R/f'{oid}_final.json')); h=his[oid]; q=Q[oid]; Ci=np.linalg.inv(np.array(q['cov'])); p0=np.array(q['p']); B=np.array(F['B'])
    O={'ours':(*rt.state(F['p'],B),rt.T0),'parent':(np.array([float(h[c]) for c in ('x_au','y_au','z_au')]),np.array([float(h[c]) for c in ('vx_au_d','vy_au_d','vz_au_d')]),float(h['epoch_jd_tdb'])-2400000.5)}
    print('##',oid); T={}; out[oid]=dict(seasons={})
    for y in (2024,2025):
        M=rt.Maps(D,oid,y); ut,ui=np.unique(M.utc,return_inverse=True); ob=E.ctio(ut); V={}
        for w,(x,v,t0) in O.items():
            ra,de=rt.orbit(E,x,v,t0,ut,ob); ra,de=ra[ui],de[ui]; V[w]=np.array([rt.bil(M.b[M.at[j]],*rt.pix(M.rows[j]['c0'],M.rows[j]['cf'],ra[j],de[j])) if M.ok[j] and M.at[j] is not None else np.nan for j in range(len(ra))])
        k=np.isfinite(V['ours'])&np.isfinite(V['parent']); n,a=M.night[k],M.a[k]
        for w in O: s=V[w][k]; T[w,y]=(comb(n,s,a,4,5),comb(n,s,a,99,99)); 
        out[oid]['seasons'][y]=dict(nights=len(np.unique(n)),nights_above_5=int(sum(abs((np.clip(V['ours'][k][n==z],-4,4)*a[n==z]).sum()/np.sqrt((a[n==z]**2).sum()))>5 for z in np.unique(n))))
        print(y,'exposures',k.sum(),'share above the exposure clip (ours) %.2f'%(V['ours'][k]>4).mean(),'nights above 5:',sum(abs((np.clip(V['ours'][k][n==z],-4,4)*a[n==z]).sum()/np.sqrt((a[n==z]**2).sum()))>5 for z in np.unique(n)),'of',len(np.unique(n)),{w:'clipped %.2f plain %.2f'%T[w,y] for w in O})
    for c,l in ((0,'clipped'),(1,'plain')): out[oid][l]=float(sum(T['ours',y][c]**2-T['parent',y][c]**2 for y in (2024,2025))); print('  ',l,'2 ln L ours - parent (images only) %.1f'%(sum(T['ours',y][c]**2-T['parent',y][c]**2 for y in (2024,2025))))

(R/'clipcheck.json').write_text(json.dumps(out,indent=0)+'\n',newline='\n')

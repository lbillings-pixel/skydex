"""Controls only, no candidate is matched: orbit code against the known objects; how far the short Roman arcs predict."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); W=os.environ["MPC_WORK"]; from core import *
D=detections(); N,E,X=elements(W+"/dl/Distant.txt"); print("Distant.txt objects",len(N))
K={"2015 TP362":"R1400-K006","2017 RZ137":"R1400-K007","2025 VG39":"R1400-K004"}
for n,i in K.items():
    j=[q for q,x in enumerate(N) if x.endswith(n)]; print(n,"rows",len(j)); 
    if not j: continue
    e=E[j[:1]]; d=D[i]; off=[]
    for t,r,dd,_ in d:
        a,b,dist=seen(e,t,roman(t)); off.append(((a[0]-r)*3600*np.cos(np.radians(dd)),(b[0]-dd)*3600))
    off=np.array(off); print("  epoch",e[0,0],"offset from Roman detections (arcsec) mean",off.mean(0).round(2),"spread",off.std(0).round(3),"distance",dist.round(1))
    t0,st,w,c,dof=samples(d); dg=np.linalg.norm(st[:,:3]-roman(t0),axis=1); m=(w*dg).sum(); print("  samples",len(w),"chi2 %.1f/%d"%(c,dof),"dist %.1f +- %.1f"%(m,np.sqrt((w*(dg-m)**2).sum())))
    s=np.array([off.mean(0)[0],off.mean(0)[1]])
    for dt in (-15,-30,-60,-120,-240,-365,-500,-730,-1000):
        o=earth(t0+dt); a,b=sky(move(st,dt)[:,:3]-o); A,B,_=seen(e,t0+dt,o); cx=np.cos(np.radians(B[0])); x=(a-A[0])*3600*cx; y=(b-B[0])*3600
        mx,my=(w*x).sum(),(w*y).sum(); C=np.cov(np.c_[x,y].T,aweights=w); q=np.array([mx+s[0],my+s[1]]); ev=np.sqrt(np.linalg.eigvalsh(C))
        print("  dt %5d d: predicted minus true place %7.1f %7.1f arcsec; 1-sigma ellipse %.1f x %.1f; chi2 (2) %.1f"%(dt,mx+s[0],my+s[1],ev[1],ev[0],np.dot(q,np.linalg.solve(C+np.eye(2),q))))

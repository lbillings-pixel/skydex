import sys,os,io,contextlib; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()): from refit import refit,D,T,csv,np,R
from core import samples,move,earth,sky
i="R1400-S055"; o=[x for x in csv.DictReader(open(R+"objects.csv",encoding="utf-8")) if x["id"]==i][0]; print({k:o[k] for k in("mag_median","dist_lo_au","dist_best_au","dist_hi_au","n_epochs","arc_days")})
k=np.array(sorted(T[("P22dIqT","F52")])); print(len(k),"points"); c,f,ct=refit(D[i],k,.7); print("joint fit chi2/dof %.2f, tracklet part %.1f for %d numbers"%(c/f,ct,2*len(k)))
t0,st,w,_,_=samples(D[i]); m=move(st,k[0,0]-t0); e=1/24; a,b=sky(m[:,:3]-earth(k[0,0])); a2,b2=sky(m[:,:3]+m[:,3:]*e-earth(k[0,0]+e)); r=np.hypot((a2-a)*np.cos(np.radians(b)),b2-b)*3600; print("allowed speed %.2f to %.2f arcsec/h; tracklet 6.0"%(r.min(),r.max()))

import csv, json, sys, numpy as np
S={r["id"]:r for r in csv.DictReader(open(sys.argv[1]))}; O={r["id"]:r for r in csv.DictReader(open(sys.argv[2]))}; J=json.load(open(sys.argv[3]))
T=[r for r in S.values() if r["verdict"]=="seen again" and r["group"]=="accepted"]; f=float
out=[r["id"] for r in T if not f(O[r["id"]]["dist_lo_au"])<=f(r["dist_au"])<=f(O[r["id"]]["dist_hi_au"])]
print("seen again accepted",len(T),"new distance outside the first page's range:",len(out),out)
w0=[(f(O[r["id"]]["dist_hi_au"])-f(O[r["id"]]["dist_lo_au"]))/2 for r in T]; w1=[max(f(r["hi95"])-f(r["lo95"]),f(r["hi_pass_out"])-f(r["lo_pass_out"]))/2 for r in T]
print("half width of the page's range %.2f -> quoted now %.2f, median ratio %.1f; improved for %d"%(np.median(w0),np.median(w1),np.median(np.array(w0)/w1),sum(a>b for a,b in zip(w0,w1))))
d=np.array([f(r["dist_au"]) for r in T]); print("distance bins <30,30-36,36-42,42-48,48-60,>60:",np.histogram(d,[0,30,36,42,48,60,200])[0].tolist())
print("prov", [(r["id"],r["dist_au"],r["verdict"]) for r in S.values() if r["group"]=="provisional" and r["verdict"]=="seen again"])
for i,q in J["far"].items():
    lo=min(q["formal95"][0],*q["without"].values()); hi=max(q["formal95"][1],*q["without"].values()); print(i,"mag",S[i]["mag"],"first",S[i]["dist_first_au"],"+-",S[i]["sigma_first_au"],"now %.1f"%q["dist"],"range all %.1f-%.1f"%(lo,hi),"perihelion if bound > %.1f, %.1f-%.1f without any one pass"%(q["perihelion_if_bound"],min(q["perihelion_without"].values()),max(q["perihelion_without"].values())),"chi2",S[i]["chi2"],"/",S[i]["dof"])

"""Webb 3.6-4.3 micron colours (AB) of model atmospheres from the SVO theory server, as the reference for the T star's colours: BT-Settl CIFIST (M giants-like low gravity, M and L dwarfs), ATMO 2020 equilibrium and weak
non-equilibrium (L and T dwarfs). usage: models.py <tools dir> <filter dir> <model dir> <tphot.json> <quick_look.json> <out.json>"""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, sys.argv[1])
import fetch

F, O = Path(sys.argv[2]), Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); SV = "http://svo2.cab.inta-csic.es/theory/"
f = F / "F405N.dat"
if not f.exists(): f.write_bytes(fetch.get(SV + "fps/getdata.php?format=ascii&id=JWST/NIRCam.F405N", timeout=120))
CV = {b: np.loadtxt(F / f"{b}.dat") for b in ("F150W", "F360M", "F405N", "F430M")}


def ab(b, lam, fl):
    x, t = CV[b].T; t = np.clip(t, 0, None); g = (lam > x[0] * .98) & (lam < x[-1] * 1.02); l, q = lam[g], fl[g]; T = np.interp(l, x, t, left=0, right=0); return -2.5 * np.log10(np.trapezoid(q * T * l, l) / np.trapezoid(T / l, l) / 2.998e18 / 3631e-23)


R = []
for model, lo, hi, gr in (("bt-settl-cifist", 3300, 3900, 2.5), ("bt-settl-cifist", 3000, 3800, 5.0), ("bt-settl-cifist", 1800, 2400, 5.0), ("atmo2020_ceq", 700, 1800, 5.0), ("atmo2020_neq_weak", 700, 1800, 5.0)):
    m = O / f"{model}_{lo}_{hi}_{gr}.xml"
    if not m.exists(): m.write_bytes(fetch.get(SV + f"newov2/ssap.php?model={model}&teff_min={lo}&teff_max={hi}&logg_min={gr}&logg_max={gr}", timeout=180))
    t = m.read_text(errors="replace"); L = sorted(set(int(x) for x in re.findall(r"fid=(\d+)", t))); print(model, lo, hi, gr, "spectra", len(L))
    for i in L[:40]:
        s = O / f"{model}_{i}.txt"
        if not s.exists(): s.write_bytes(fetch.get(SV + f"newov2/ssap.php?model={model}&fid={i}&format=ascii", timeout=300))
        q = s.read_text(errors="replace"); hd = dict(re.findall(r"#\s*(teff|logg|meta)\s*=\s*([-\d.]+)", q)); d = np.array([l.split()[:2] for l in q.splitlines() if l and l[0] not in "#<" and len(l.split()) >= 2], float)
        if float(hd.get("meta", 0)) != 0 or d[-1, 0] < 46000: continue
        v = {b: ab(b, d[:, 0], d[:, 1]) for b in CV}; R.append(dict(model=model, teff=float(hd["teff"]), logg=float(hd["logg"]), c360_430=v["F360M"] - v["F430M"], c360_405=v["F360M"] - v["F405N"], c405_430=v["F405N"] - v["F430M"], c150_430=v["F150W"] - v["F430M"]))
R.sort(key=lambda r: (r["model"], r["logg"], r["teff"]))
for r in R: print("  %-18s Teff %4.0f logg %.1f  F360M-F430M %6.2f  F360M-F405N %6.2f  F405N-F430M %6.2f" % (r["model"], r["teff"], r["logg"], r["c360_430"], r["c360_405"], r["c405_430"]))
g = [r for r in R if r["logg"] == 2.5]; ref = {k: float(np.median([r[k] for r in g])) for k in ("c360_430", "c360_405", "c405_430")}; P = json.load(open(sys.argv[4])); obs = dict(c360_430=P["F360M-F430M"], c360_405=P["F360M-F405N"], c405_430=P["F405N-F430M"])
print("\ncolours relative to cool giants (models: median of BT-Settl logg 2.5, 3300-3900 K; star: relative to M33 stars nearby)"); print("  T star             ", *("%s %.2f +- %.2f" % (k, obs[k]["diff"], obs[k]["err"]) for k in obs))
for r in R:
    if r["logg"] == 5: r["rel"] = {k: r[k] - ref[k] for k in ref}; r["chi2"] = float(sum(((r["rel"][k] - obs[k]["diff"]) / np.hypot(obs[k]["err"], .1)) ** 2 for k in ("c360_430", "c360_405"))); print("  %-18s %4.0f K" % (r["model"], r["teff"]), *("%s %5.2f" % (k, r["rel"][k]) for k in ref), " chi2 %.1f" % r["chi2"])
json.dump(dict(ref=ref, models=R), open(sys.argv[6], "w"), indent=1)

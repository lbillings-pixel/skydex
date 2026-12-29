"""How far must a search path be shifted so that no allowed orbit, once shifted, can come within 10 arcsec of any other allowed orbit in any exposure? Geometry and the Roman fit only: no image, no score.
Two allowed orbits differ by at most 6 sigma (3 each); per exposure that is an ellipse on the sky; the shift, less 10 arcsec, must lie outside it. usage: safeshift.py <code dir> <data dir> <results dir> <ids...>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[1]); import orbit as o
D, R = Path(sys.argv[2]), Path(sys.argv[3]); Rf = o.Ref(D / "ref"); Q = {z["id"]: z for z in json.load(open(D / "step1.json"))["objects"]}; PL = {y: json.load(open(D / f"plan{y}.json")) for y in (2024, 2025)}
for i in sys.argv[4:]:
    i = "R1400-" + i; q = Q[i]; B, p, C = np.array(q["B"]), np.array(q["p"]), np.array(q["cov"]); z = json.load(open(R / f"{i}_null25.json"))["res"]; a = np.array(z[0]["sh"]) / z[0]["shift"]; sh = np.array([abs(r["shift"]) for r in z]); out = []
    for y in (2024, 2025):
        ut = np.unique([r["utc"] for r in PL[y][i]]); J = o.jac(p, B, ut, Rf.ctio(ut), Rf); S = np.einsum("tki,ij,tlj->tkl", J, C, J); m = np.sqrt(np.einsum("k,tkl,l->t", a, np.linalg.inv(S), a)); v = 6 / m + 10; out.append((np.median(v), v.max()))
    s = max(out[0][1], out[1][1]); print(i, "safe shift (arcsec): 2024 median %.0f, largest %.0f | 2025 median %.0f, largest %.0f" % (*out[0], *out[1]), "| of the", len(sh), "shifts, safe in every exposure of 2024:", int((sh >= out[0][1]).sum()), "of both:", int((sh >= s).sum()))

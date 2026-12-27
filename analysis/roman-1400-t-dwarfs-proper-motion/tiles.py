"""Expected and found T dwarfs by VIDEO tile, each with its own time gap. usage: tiles.py <leak_tile_w.json> <.._c.json> <.._e.json> <survivors.json> <phot_point.npz> <out.json>
Tile edges: midpoints between the J stack centres (34.425, 35.500, 36.575). Share of the area = share of the static F129 point sources."""
import json, sys
import numpy as np
from math import exp, factorial
a = sys.argv[1:]; L = [json.load(open(f)) for f in a[:3]]; S = np.array([r["ra_video"] for r in json.load(open(a[3]))["rows"]]); A = np.load(a[4])["pairs"]; e = [0, 34.9625, 36.0375, 99]
n = lambda x: np.histogram(x, e)[0]; share = n(A[:, 16]) / len(A); T = [l["SUMMARY"]["T4plus_expected"][-1] for l in L]; K = [l["SUMMARY"]["star_leak"][-1] for l in L]
o = dict(years=[l["sensitivity_run"]["base"] for l in L], share=share.round(3).tolist(), expected_T4plus=(share * T).round(2).tolist(), expected_total=round(float(share @ T), 2), star_leak=round(float(share @ K), 4), found=n(S).tolist(), found_total=len(S))
o["poisson_p_at_least_found"] = round(1 - sum(exp(-(share @ T)) * (share @ T) ** k / factorial(k) for k in range(len(S))), 4); json.dump(o, open(a[5], "w"), indent=1); print(o)

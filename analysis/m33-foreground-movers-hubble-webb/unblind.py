"""First count: L and T stars that meet the rule for "moved" after amendments A1-A3. Same arguments as gates.py, then the output json.
Type from the Hubble colours (as in gate 4); then the Webb colours, corrected by the aperture zero points of gate 3, are compared with the same box."""
import contextlib
import io
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gates as G
import mover as V
import types_ as T

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); D = H.D; L = G.labels(H); dT = G.T_JWST - G.T_HST; out = {}
with contextlib.redirect_stdout(io.StringIO()): Z = G.dwarfs(H, Ws, a)
for W in Ws:
    S = G.sigmas(H, W)["R"]; k = np.nonzero(H.R & W.ok & np.isfinite(W.pred["f150w"]))[0]; e = W.pred["f150w"][k]; sg = S(e, D["f160w_crowd"][k]); P = V.pairs(W, "f150w", H.xy[k], e, k, sg); s = W.S["f150w"]; z150, z090, z212 = Z[W.tile]
    for t in "LT": print(W.tile, "type", t, "stars", int((L[k] == t).sum()), "meeting rules 1-6 at any separation up to %.1f arcsec:" % V.DMAX, int((L[P["row"]] == t).sum()), "within the range kept for the type:", int(((L[P["row"]] == t) & (P["d"] < V.RANGE[t])).sum()))
    for p in P[np.isin(L[P["row"]], ("L", "T"))]:
        r, w, t = int(p["row"]), int(p["w"]), str(L[p["row"]])
        if p["d"] >= V.RANGE[t]: continue
        c, er = {}, {}
        for n, b, x, y, z in (("F090W-F150W", "f090w", 1, -1, z090 - z150), ("F150W-F212N", "f212n", -1, 1, z150 - z212)):
            j = s["to_" + b][w]; c[n] = x * W.S[b]["mag"][j] + y * s["mag"][w] - z if j >= 0 else np.nan; er[n] = 1.0857 * np.hypot(1 / W.S[b]["sn"][j], 1 / s["sn"][w]) if j >= 0 else np.nan
        box = [q for q in T.BOX[t] if q[0] in c]; ok = bool(T.inside({n: np.array([v]) for n, v in c.items()}, {n: np.array([v]) for n, v in er.items()}, box)[0][0]) if box else None
        ra, de = V.sky(H.xy[[r]]); q = dict(row=r, tile=W.tile, type=t, ra=float(ra[0]), dec=float(de[0]), d=float(p["d"]), dx=float(p["dx"]), dy=float(p["dy"]), mu=float(p["d"] / dT * 1000), nsig=float(p["d"] / sg[p["i"]]), dm=float(p["dm"]), alt=int(p["alt"]), webb_colours_agree=ok, **{n: float(v) for n, v in c.items()}, **{n: float(H.col[n][r]) for n in ("F814W-F110W", "F110W-F160W")}, **{b + "_" + x: float(D[b + "_" + x][r]) for b in ("f814w", "f110w", "f160w") for x in ("vega", "snr", "crowd", "sharp")})
        if r not in out or W.tile == "o009": out[r] = q
R = sorted(out.values(), key=lambda q: (q["type"], q["f160w_vega"])); json.dump(R, open(sys.argv[7], "w"), indent=1)
print("\nFIRST COUNT, unique stars:", {t: sum(q["type"] == t for q in R) for t in "LT"}, "with Webb colours of the same type:", {t: sum(q["type"] == t and bool(q["webb_colours_agree"]) for q in R) for t in "LT"})
for q in R: print(q["type"], q["row"], q["tile"], "%.6f %+.6f" % (q["ra"], q["dec"]), "F160W %.2f" % q["f160w_vega"], "S/N 814/110/160 %.0f %.0f %.0f" % tuple(q[b + "_snr"] for b in ("f814w", "f110w", "f160w")), "| 814-110 %.2f 110-160 %.2f 090-150 %.2f 150-212 %.2f" % tuple(q[c] for c in ("F814W-F110W", "F110W-F160W", "F090W-F150W", "F150W-F212N")), "| d %.3f (%+.3f %+.3f) %.0f sigma, %.1f mas/yr, dm %+.2f alt %d crowd %.2f" % (q["d"], q["dx"], q["dy"], q["nsig"], q["mu"], q["dm"], q["alt"], q["f160w_crowd"]), "Webb colours", "agree" if q["webb_colours_agree"] else "DISAGREE")

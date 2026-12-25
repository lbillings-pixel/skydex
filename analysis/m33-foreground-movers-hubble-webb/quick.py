"""Quick look at the stars of the first count, numbers only: (1) F360M-F430M (methane) at the Webb place, against M33 stars nearby and the Gaia movers; position there against F150W; (2) what Webb shows at the old place (blend test).
usage: gates.py arguments, then first_count.json, spec dir, filter dir, out.json"""
import contextlib
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gates as G
import mos
import mover as V

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); D = H.D; C = json.load(open(sys.argv[7])); S, F = Path(sys.argv[8]), Path(sys.argv[9])
with contextlib.redirect_stdout(io.StringIO()): got = G.controls(H, Ws, a)

def syn(b, lam, fl):
    x, t = np.loadtxt(F / f"{b}.dat").T; t = np.clip(t, 0, None); dx = np.gradient(x); inside = (x >= lam[0]) & (x <= lam[-1])
    if (t * dx * x)[~inside].sum() > .02 * (t * dx * x).sum(): return np.nan
    f = np.interp(x, lam, fl); return -2.5 * np.log10((f * t * x * dx)[inside].sum() / ((t * dx / x)[inside].sum() * 2.998e18) / 3631e-23)

print("SpeX standards reach 4.3 micron?", end=" "); n = 0
for e in json.load(open(S / "pick.json")):
    A = fits.open(io.BytesIO(gzip.open(S / "fits" / (e[3] + ".gz")).read()))[0].data.astype(float); g = np.isfinite(A[0]) & np.isfinite(A[1]); n += np.isfinite(syn("F430M", A[0][g] * 1e4, A[1][g]))
print(n, "of", len(json.load(open(S / "pick.json"))))

for W in Ws:
    s = W.S["f150w"]; M = {b: mos.Mosaic(a["data"], W.tile, b) for b in ("f360m", "f430m")}; ra, de = V.sky(s["raw"]); tr = s["tree"]; bright = (s["mag"] > 18.5) & (s["mag"] < 21.5) & np.isfinite(s["xy"]).all(1); bt = cKDTree(s["xy"][bright]); bi = np.nonzero(bright)[0]
    def lw(w):
        """Magnitudes and offsets from F150W (arcsec, east and north) in F360M and F430M of Webb source w and of up to 60 stars within 15 arcsec."""
        near = [x for x in bi[bt.query_ball_point(s["xy"][w], 15.0)] if x != w]; near = np.array(sorted(near, key=lambda x: s["mag"][x])[:60], int); j = np.r_[w, near]; out = []
        for b, m in M.items():
            x, y = m.xy(ra[j], de[j]); P, fx, fy = m.stamps(x, y, 16); c = mos.centroid(P, m.scale); o = np.nanmedian((c - np.c_[fx, fy])[1:], 0); q = mos.photometry(P, fx + o[0], fy + o[1], m.scale)
            with np.errstate(all="ignore"): out.append((8.90 - 2.5 * np.log10(q[:, 0] * m.jy), (c - np.c_[fx, fy] - o) * m.scale * 1000, q[0, 0] / q[0, 2]))
        return out, len(near)
    ref = []
    for r, w in got[W.tile]:
        (p, q), n = lw(w); ref.append((p[0] - q[0])[0] - np.nanmedian((p[0] - q[0])[1:]))
    print("\n" + W.tile, "Gaia movers (M dwarfs), F360M-F430M minus that of M33 stars nearby: 16/50/84%", np.nanpercentile(ref, (16, 50, 84)).round(2), "n", np.isfinite(ref).sum())
    for c in C:
        if c["tile"] != W.tile: continue
        new = np.array([H.xy[c["row"]] + [c["dx"], c["dy"]]]); w = int(tr.query(new)[1][0]); (p, q), n = lw(w); col = p[0] - q[0]; old = H.xy[c["row"]]; e = W.pred["f150w"][c["row"]]
        c["lw"] = dict(f360m=float(p[0][0]), f430m=float(q[0][0]), colour=float(col[0]), field=float(np.nanmedian(col[1:])), field_sd=float(1.4826 * np.nanmedian(np.abs(col[1:] - np.nanmedian(col[1:])))), sn360=float(p[2]), sn430=float(q[2]), dpos360=p[1][0].tolist(), dpos430=q[1][0].tolist())
        print("\n%s %d F160W %.2f mu %.1f: F360M %.2f (S/N %.0f) F430M %.2f (S/N %.0f), F360M-F430M %.2f, M33 stars nearby %.2f +- %.2f (n %d); place in F360M minus F150W" % (c["type"], c["row"], c["f160w_vega"], c["mu"], p[0][0], p[2], q[0][0], q[2], col[0], np.nanmedian(col[1:]), c["lw"]["field_sd"], n), p[1][0].round(0), "F430M", q[1][0].round(0), "mas")
        c["at_old_place"] = [(round(float(np.hypot(*(s["xy"][x] - old))), 3), round(float(s["mag"][x] - e), 2)) for x in sorted(tr.query_ball_point(old, 0.25), key=lambda x: np.hypot(*(s["xy"][x] - old))) if s["mag"][x] - e < 4]
        k = [x for x in cKDTree(H.xy).query_ball_point(old, 0.35) if x != c["row"]]; print("   Webb F150W sources within 0.25 of the OLD place (arcsec, mag fainter than the star should be):", c["at_old_place"]); print("   other Hubble stars within 0.35 (arcsec, F160W minus the star's, F814W minus the star's):", [(round(float(np.hypot(*(H.xy[x] - old))), 2), round(float(D["f160w_vega"][x] - D["f160w_vega"][c["row"]]), 1), round(float(D["f814w_vega"][x] - D["f814w_vega"][c["row"]]), 1)) for x in k][:8])
        f = [10 ** (-.4 * m) for d, m in c["at_old_place"] if d < 0.12]; c["flux_at_old"] = float(sum(f)); print("   Webb light within 0.12 arcsec of the old place / expected: %.2f" % c["flux_at_old"])
json.dump(C, open(sys.argv[10], "w"), indent=1)

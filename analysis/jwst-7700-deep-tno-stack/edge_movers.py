"""Two-epoch movers on RAW _cal exposures (no resampled grid, so edge dithers count). Same-dither exposures of the other two epochs are the template.
Distance is fitted to the two complete epochs only; the missing epoch is then predicted and measured. Not pre-registered (amendment A6).

usage: edge_movers.py <analysis_dir> <proc_dir> <cal_dir> <out.json>"""
import sys, json, math, glob, numpy as np, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1]); import link_all as LA; from link import Orbit, GM, AS; from check_links import TEXP, phot; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
proc, cal = sys.argv[2:4]
def work(a):
    name, det, p, q = a; s = 3 - p - q; J = dict(name=name, detector=det, missing_epoch=s + 1, epochs=[]); E, t, ra0, de0 = LA.load(proc, cal, ""); tm = t.mean(); n, e, u = LA.frame(ra0, de0); out = []
    m = json.load(open(f"{proc}/{det}_meta.json")); mj = np.array(m["mjd"]); ep = np.load(f"{proc}/{det}_epsf.npy").astype(float); I, Ws = [], []
    for f in m["files"]:
        with fits.open(f"{cal}/{f}", memmap=False) as h:
            z = h["SCI"].data.astype("f4"); z[(h["DQ"].data & 1) > 0] = np.nan; I.append(z - np.nanmedian(z)); Ws.append(WCS(h["SCI"].header, naxis=2))
    I = np.array(I); D = np.empty_like(I)
    for k in range(48): D[k] = I[k] - np.fmin(I[(k + 16) % 48], I[(k + 32) % 48])      # an object near the same pixel in one other epoch cannot cancel itself
    del I; D -= np.nanmedian(D.reshape(48, -1), axis=1)[:, None, None]; var = np.array([(1.4826 * np.nanmedian(np.abs(d[::7, ::7]))) ** 2 for d in D])
    i, j = E[p]["who"].index((det, 0)), E[q]["who"].index((det, 0)); oe = Orbit(t, tm, ra0, de0); oa = Orbit(mj, tm, ra0, de0)
    def path(g, d0=(0, 0), d1=(0, 0)):
        dz, px, py = oe.design(g); P = [np.array([(E[k]["X"][c] + o[0]) * dz[k] - px[k], (E[k]["Y"][c] + o[1]) * dz[k] - py[k]]) for k, c, o in ((p, i, d0), (q, j, d1))]
        v = (P[1] - P[0]) / (t[q] - t[p]); z0 = P[0] - v * oe.t[p]; dz, px, py = oa.design(g)
        X, Y = (z0[0] + v[0] * oa.t + px) / dz / AS, (z0[1] + v[1] * oa.t + py) / dz / AS; U = n[:, None] + e[:, None] * X + u[:, None] * Y; U /= np.linalg.norm(U, axis=0)
        ra, de = np.degrees(np.arctan2(U[1], U[0])) % 360, np.degrees(np.arcsin(U[2])); xy = []
        dr, dd = (np.concatenate([np.gradient(c[16*h:16*h+16], mj[16*h:16*h+16]) for h in range(3)]) * TEXP for c in (ra, de))
        for w, a, b, da, db in zip(Ws, ra, de, dr, dd):
            l = w.wcs_world2pix(a, b, 0); xy.append(w.all_world2pix(a, b, 0) if max(abs(l[0] - 1023), abs(l[1] - 1023)) < 1200 else l); xy[-1] = [float(c) for c in xy[-1]] + [float(c1 - c0) for c1, c0 in zip(w.wcs_world2pix(a + da, b + db, 0), l)]
        return np.array(xy, float), ra, de, math.hypot(*v) < math.sqrt(2 * GM * g) * g * AS
    def sn(xy, k, dx=0, dy=0):
        M = np.array([phot(D[c], var[c], xy[c, 0] + dx, xy[c, 1] + dy, ep, trail=(float(xy[c, 2]), float(xy[c, 3]))) for c in k]); B = max(M[:, 1].sum(), 1e-9); return M[:, 0].sum() / math.sqrt(B), int((M[:, 1] > 0).sum()), M[:, 0].sum() / B
    K = {k: np.arange(16*k, 16*k+16) for k in range(3)}; G = np.linspace(1 / 120, 1 / 24, 60)
    f = lambda v: -sum(sn(path(v[0] / 1000, (v[1] / 100, v[2] / 100), (v[3] / 100, v[4] / 100))[0], K[k])[0] for k in (p, q))
    g0 = max(G, key=lambda g: -f([g * 1000, 0, 0, 0, 0])); r = minimize(f, [g0 * 1000, 0, 0, 0, 0], method="Nelder-Mead", options=dict(maxfev=260, initial_simplex=np.array([[g0 * 1000, 0, 0, 0, 0]] + [list(np.array([g0 * 1000, 0, 0, 0, 0]) + np.eye(5)[c] * (1.0 if c == 0 else 2.0)) for c in range(5)])))
    g, o0, o1 = r.x[0] / 1000, r.x[1:3] / 100, r.x[3:5] / 100; xy, ra, de, bd = path(g, o0, o1); J["dist_two_epochs"] = float(1 / g); out.append(f"{name} {det} distance from epochs {p+1},{q+1}: {1/g:.1f} au, bound {bd}")
    zp = m["zp"]; mag = lambda f: round(zp - 2.5 * math.log10(f), 2) if f > 0 else None
    for k in range(3):
        z = sn(xy, K[k]); J["epochs"].append(dict(epoch=k + 1, mjd=float(mj[K[k]].mean()), sn=float(z[0]), mag=mag(z[2]), exposures=z[1], ra=float(ra[K[k]].mean()), dec=float(de[K[k]].mean()))); out.append(f"   epoch {k+1} S/N {z[0]:.1f} mag {mag(z[2])} exposures {z[1]} ra dec {ra[16*k+8]:.6f} {de[16*k+8]:.6f}" + ("  <- predicted, distance fixed" if k == s else ""))
    R = [(sn(path(h, o0, o1)[0], K[s]), 1 / h) for h in np.linspace(g * .85, g * 1.15, 241)]; b = max(R, key=lambda c: c[0][0]); J["free"] = dict(sn=float(b[0][0]), mag=mag(b[0][2]), exposures=b[0][1], dist=float(b[1])); out.append(f"   epoch {s+1}, distance free within 15%: best S/N {b[0][0]:.1f} mag {mag(b[0][2])} exposures {b[0][1]} at {b[1]:.2f} au")
    rng = np.random.default_rng(2); fam = [path(h, o0, o1)[0] for h in np.linspace(g * .85, g * 1.15, 61)]; mx = []
    for _ in range(40):
        a, rr = rng.uniform(0, 2 * math.pi), rng.uniform(12, 40); mx.append(max(sn(x, K[s], -abs(rr * math.cos(a)), rr * math.sin(a))[0] for x in fam))
    J["displaced_max"] = float(max(mx)); J["n_displaced"] = len(mx); out.append(f"   40 displaced families, highest best S/N {max(mx):.1f}"); return "\n".join(out), J
if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex:
        R = list(ex.map(work, [("mover 1", "nrca3", 0, 1), ("mover 2", "nrcb1", 1, 2)]))
    json.dump([j for _, j in R], open(sys.argv[4], "w"), indent=1)
    for r, _ in R: print(r, flush=True)

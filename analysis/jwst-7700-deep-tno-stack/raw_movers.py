"""Bright movers on raw _cal exposures, all detectors, independent of the resampled search. usage: raw_movers.py <cal_dir> <proc_dir> <out.json> <aperture_corr.json>
Template: the brighter of the same dither in the other two epochs. Sources above 6 sigma in exposures 0, 5, 10, 15 of an epoch are chained on a straight line
(0.02-0.8 arcsec/h, residual < 0.06 arcsec); at least 3 of the 4 exposures. Also counts fakes: PSFs of 27.28 mag at 200 random places and rates per detector."""
import json, sys, warnings, numpy as np
warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits; from astropy.wcs import WCS; from scipy import ndimage as ndi
SEL = (0, 5, 10, 15); DET = ["nrca1","nrca2","nrca3","nrca4","nrcb1","nrcb2","nrcb3","nrcb4"]
def work(a):
    cal, proc, d = a; m = json.load(open(f"{proc}/{d}_meta.json")); ep = np.load(f"{proc}/{d}_epsf.npy").astype(float); rng = np.random.default_rng(11); I, W = {}, {}
    for e in range(3):
        for j in SEL:
            with fits.open(f"{cal}/{m['files'][16*e+j]}", memmap=False) as h:
                s = h["SCI"].data.astype("f4"); s[(h["DQ"].data & 1) > 0] = np.nan; I[e, j] = s - np.nanmedian(s); W[e, j] = WCS(h["SCI"].header, naxis=2)
    mj = np.array(m["mjd"]); fl = 10 ** (-.4 * (27.28 + json.load(open(sys.argv[4]))["summary"]["median"] - m["zp"])); out = dict(det=d, real=[], rec=[0, 0])
    for fake in (False, True):
        for e in range(3):
            P = {}; t0 = mj[16*e:16*e+16].mean(); F = []
            if fake:
                x, y = rng.uniform(30, 2017, (2, 200)); ra, de = W[e, 0].all_pix2world(x, y, 0); sp, an = rng.uniform(.05, .45, 200), rng.uniform(0, 2*np.pi, 200); F = (ra, de, sp*np.cos(an)/.98/3600, sp*np.sin(an)/3600)
            for j in SEL:
                o = [(e+1) % 3, (e+2) % 3]; z = I[e, j].copy(); dt = (mj[16*e+j] - t0) * 24
                if fake:
                    X, Y = W[e, j].all_world2pix(F[0] + F[2]*dt, F[1] + F[3]*dt, 0); X2, Y2 = W[e, j].all_world2pix(F[0] + F[2]*(dt + .25), F[1] + F[3]*(dt + .25), 0)
                    for u, v, du, dv in zip(X, Y, X2 - X, Y2 - Y):                 # trailed over the 0.25 h exposure
                        if 12 < u < 2035 and 12 < v < 2035:
                            x0, y0 = int(round(u)), int(round(v)); g = np.mgrid[-9:10, -9:10]; z[y0-9:y0+10, x0-9:x0+10] += (fl * np.mean([ndi.map_coordinates(ep, [(g[0]-(v+q*dv-y0))*4+40, (g[1]-(u+q*du-x0))*4+40], order=1) for q in (-.4, -.2, 0, .2, .4)], axis=0)).astype("f4")
                r = z - np.fmax(I[o[0], j], I[o[1], j]); r -= np.nanmedian(r); g = ndi.gaussian_filter(np.nan_to_num(r), .8); sg = 1.4826*np.median(np.abs(g)); pk = (g == ndi.maximum_filter(g, 5)) & (g > 6*sg)
                yy, xx = np.nonzero(pk); c = [(g[yy+a, xx+b] if True else 0) for a, b in ((0, 0),)][0]; yi, xi = np.clip(yy, 1, 2046), np.clip(xx, 1, 2046)
                q = lambda l, c0, r0: np.clip(.5*(l-r0)/np.minimum(l-2*c0+r0, -1e-9), -.5, .5); fx = xx + q(g[yi, xi-1], g[yi, xi], g[yi, xi+1]); fy = yy + q(g[yi-1, xi], g[yi, xi], g[yi+1, xi])
                ra, de = W[e, j].all_pix2world(fx, fy, 0); P[j] = np.stack([ra*.98*3600, de*3600, c/sg, np.full(len(ra), dt)], 1)
            ch = []
            for a, b in ((0, 15), (0, 10), (5, 15)):
                A, B = P[a], P[b]
                if not len(A) or not len(B): continue
                for p in A:
                    D = B[0, 3] - A[0, 3]; r = np.hypot(B[:, 0]-p[0], B[:, 1]-p[1])
                    for q2 in B[(r < .8*D) & (r > .02*D)]:
                        v = (q2[:2]-p[:2])/D; hit = [p, q2]
                        for k in SEL:
                            if k in (a, b) or not len(P[k]): continue
                            c = P[k][np.hypot(P[k][:, 0]-p[0]-v[0]*(P[k][0, 3]-p[3]), P[k][:, 1]-p[1]-v[1]*(P[k][0, 3]-p[3])) < .06]
                            if len(c): hit.append(c[np.argmax(c[:, 2])])
                        if len(hit) >= 3: z0 = p[:2] - v*p[3]; ch.append((len(hit), float(np.median([h[2] for h in hit])), float(z0[0]/.98/3600), float(z0[1]/3600), float(v[0]), float(v[1])))
            if fake:
                C = np.array([c[2:4] for c in ch]) if ch else np.zeros((0, 2)); out["rec"][1] += 200; out["rec"][0] += int(sum(len(C) and (np.hypot((C[:, 0]-i)*.98, C[:, 1]-k)*3600).min() < .1 for i, k in zip(F[0], F[1])))
            else:
                for c in sorted(ch, reverse=True):
                    if not any(o[0] == e+1 and np.hypot((o[3]-c[2])*.98, o[4]-c[3])*3600 < .5 for o in out["real"]): out["real"].append((e+1,) + c)
    s = np.load(f"{proc}/{d}_static.npy"); w = WCS(fits.getheader(f"{cal}/{m['files'][0]}", "SCI"), naxis=2); sg = float(np.sqrt(np.mean(m["var"]))); R = []
    for c in out["real"]:                                       # stationary source within 6 pixels, in sigma of one exposure; above 100 the chain is a subtraction residual
        x, y = (int(round(float(v))) + m["pad"] for v in w.all_world2pix(c[3], c[4], 0)); b = s[max(y-6, 0):y+7, max(x-6, 0):x+7]; pk = float(np.nanmax(b)) / sg if b.size and np.isfinite(b).any() else -1.0; R.append(dict(epoch=c[0], exposures=c[1], sn=c[2], ra=c[3], dec=c[4], rate=[c[5], c[6]], static_sigma=pk, residual=pk > 100))
    out["real"] = R; return out
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(work, [(sys.argv[1], sys.argv[2], d) for d in DET]))
    json.dump(R, open(sys.argv[3], "w"))
    for r in R:
        print(r["det"], "27.28 mag fakes recovered", r["rec"], "| real chains (epoch, n exp, S/N, ra, dec, rate as/h):", len(r["real"]))
        for c in r["real"]:
            if not c["residual"]: print("    not on a bright stationary source: epoch", c["epoch"], "S/N", round(c["sn"], 1), round(c["ra"], 5), round(c["dec"], 5), "static sigma", round(c["static_sigma"], 1))
    q = [c for r in R for c in r["real"]]; print("chains", len(q), "on bright stationary sources", sum(c["residual"] for c in q), "weakest of those, sigma", round(min(c["static_sigma"] for c in q if c["residual"])))

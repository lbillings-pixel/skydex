"""Search one object in one season of DECam flux maps (reduce.py). Library; run by link.py.
Every tried orbit is a point u in the few modes of the allowed region that move it on the sky; pixel places are cubic polynomials in u, checked against full integrations."""
import itertools, os
from pathlib import Path
import numpy as np, torch
import orbit as o, grid
from reduce import poly
torch.cuda.set_per_process_memory_fraction(float(os.environ.get("DECAM_GPU_FRACTION", 0.92)))  # beyond this the process frees its unused blocks (or stops with an error) instead of spilling into main memory
DEV = "cuda"; COL = dict(g=1.45, r=0.70, i=0.40)  # expected AB minus F146 (neutral-to-red object); used for weights only
CLIP, NCLIP, MINN, NREF, TMAX, TERR = 4.0, 5.0, 5, 30, 4.0, 0.20
NIGHT = lambda t: int(t - 0.2)
def local(sn, q=64):
    """A3: rough patches (bright-star halos, bad columns) are scaled down by their own scatter in cells of 64 pixels, never up"""
    ny, nx = sn.shape; c = sn[:ny // q * q, :nx // q * q].reshape(ny // q, q, nx // q, q).permute(0, 2, 1, 3).reshape(ny // q, nx // q, -1)[..., ::3]
    m = torch.nanmedian(c, -1).values; d = 1.4826 * torch.nanmedian((c - m[..., None]).abs(), -1).values; m, d = torch.nan_to_num(m), torch.nan_to_num(d, nan=1.).clamp_min(1.)
    up = lambda x: torch.nn.functional.interpolate(x[None, None], size=(ny, nx), mode="bilinear", align_corners=False)[0, 0]
    return (sn - up(m)) / up(d)
class Season:
    def __init__(s, q, rows, red, R, p=None, C=None, plants=False, log=print, extra=(), store=None):
        s.R, s.q = R, q; s.B = np.array(q["B"]); s.p = np.array(q["p"] if p is None else p); s.C = np.array(q["cov"] if C is None else C); Z = []
        for r in rows:
            f = Path(red) / f"{r['md5']}_{r['hdu']}.npz"
            if f.exists(): z = np.load(f); Z.append(dict(r, file=str(f), sig=float(z["sig"]), c0=z["c0"], cf=z["cf"], scat=float(z["scat"]), fwhm=float(z["fwhm"])))
        Z.sort(key=lambda r: r["utc"]); s.Z = Z; s.t = np.array([r["utc"] for r in Z]); s.ut, s.ui = np.unique(s.t, return_inverse=True); s.ob = R.ctio(s.ut); s.night = np.array([NIGHT(t) for t in s.t])
        s.M, s.amp = grid.modes(s.p, s.C, s.B, s.ut, s.ob, R); s.act = [k for k in range(6) if 3 * s.amp[k] > 0.05] or [0]; s.nom = o.path(s.p, s.B, s.ut, s.ob, R)[0][s.ui]
        # A3: every other reduced detector of the season can serve as sky for the template
        mine = {(r["md5"], r["hdu"]) for r in Z}; E = [dict(r) for r in extra if (r["md5"], r["hdu"]) not in mine and Path(r["file"]).exists() and any(abs(r["ra0"] - w["ra0"]) < .28 and abs(r["de0"] - w["de0"]) < .14 for w in Z)]
        if E: t = np.array([r["utc"] for r in E]); ut, i = np.unique(t, return_inverse=True); n = o.path(s.p, s.B, ut, R.ctio(ut), R)[0][i]
        for k, r in enumerate(E): z = np.load(r["file"]); r.update(nom=n[k], sig=float(z["sig"]), c0=z["c0"], cf=z["cf"])
        s.E = E
        if store and Path(store).with_suffix(".json").exists():  # cleaned images of an earlier stage, same images and templates
            import json; m = json.load(open(Path(store).with_suffix(".json"))); assert m["keys"] == [[r["md5"], r["hdu"]] for r in Z] and m["extra"] == len(E), "stored images do not match"
            b = np.load(store, mmap_mode="r"); s.S = [None if k is None else b[k] for k in m["at"]]; s.ok = np.array(m["ok"]); s.a = np.array(m["a"]); s.expect = m["expect"]; s.nref = m["nref"]; log(f"{s.q['id']}: stored images, {len(Z)} detectors, {int(s.ok.sum())} with a template, expected score {s.expect:.1f}")
        else:
            s.maps(log)
            if store:
                import json; J = [j for j in range(len(Z)) if s.S[j] is not None]; Path(store).parent.mkdir(exist_ok=True); b = np.lib.format.open_memmap(store, mode="w+", dtype=np.float16, shape=(len(J), *s.S[J[0]].shape))
                for k, j in enumerate(J): b[k] = s.S[j]
                b.flush(); del b; at = {j: k for k, j in enumerate(J)}; Path(store).with_suffix(".json").write_text(json.dumps(dict(keys=[[r["md5"], r["hdu"]] for r in Z], extra=len(E), at=[at.get(j) for j in range(len(Z))], ok=[bool(x) for x in s.ok], a=s.a.tolist(), expect=s.expect, nref=[int(x) for x in s.nref])))
        s.setpoly()
    def to_pix(s, r, xy):
        """tangent-plane arcsec of the object's plane -> pixels of detector r"""
        ra, de = o.sky(xy, s.B); ex, ey = (ra - r["c0"][0]) * np.cos(np.radians(r["c0"][1])) * 3.6, (de - r["c0"][1]) * 3.6; return poly(ex, ey) @ r["cf"]
    def maps(s, log):
        """subtract the fixed sky: mean of the flux maps of other nights (same band, object elsewhere by 6 arcsec or more), then S/N per pixel"""
        Z = s.Z; ny, nx = np.load(Z[0]["file"])["F"].shape; gx, gy = np.meshgrid(np.linspace(0, nx - 1, 17), np.linspace(0, ny - 1, 33)); S, keep = [], []; s.sig_eff = []
        for r in Z:  # inverse polynomial on scaled pixels
            ex, ey = np.meshgrid(np.linspace(-.60, .60, 30), np.linspace(-.32, .32, 24)); sky = np.c_[ex.ravel(), ey.ravel()]; P = poly(sky[:, 0], sky[:, 1]) @ r["cf"]  # units: degrees x 3.6
            k = (P[:, 0] > -100) & (P[:, 0] < nx + 100) & (P[:, 1] > -100) & (P[:, 1] < ny + 100); V = poly((P[k, 0] - nx / 2) / 1000, (P[k, 1] - ny / 2) / 2000); r["inv"] = np.linalg.lstsq(V, sky[k], rcond=None)[0]; r["inverr"] = abs(V @ r["inv"] - sky[k]).max() * 1e6
        jx, jy = torch.meshgrid(torch.arange(ny, device=DEV, dtype=torch.float64), torch.arange(nx, device=DEV, dtype=torch.float64), indexing="ij"); a, b = (jy - nx / 2) / 1000, (jx - ny / 2) / 2000
        base = torch.stack([torch.ones_like(a), a, b, a * a, a * b, b * b, a**3, a * a * b, a * b * b, b**3], -1); del jx, jy, a, b
        T = lambda x: torch.as_tensor(np.nan_to_num(x), device=DEV, dtype=torch.float32)
        A = Z + s.E; nt = [NIGHT(w["utc"]) for w in A]; nm = [*s.nom, *[w["nom"] for w in s.E]]; cache = {}
        def flux(k):
            if k not in cache:
                if len(cache) >= 380: cache.pop(next(iter(cache)))
                cache[k] = np.clip(np.load(A[k]["file"])["F"], -6e4, 6e4).astype(np.float16)  # half the memory; brighter pixels are masked anyway
            else: cache[k] = cache.pop(k)
            return cache[k]
        S = [None] * len(Z); keep = [False] * len(Z); s.sig_eff = [np.inf] * len(Z); s.nref = [0] * len(Z)
        for j in sorted(range(len(Z)), key=lambda j: (Z[j]["filt"], round(float(Z[j]["c0"][0]), 1), round(float(Z[j]["c0"][1]), 1))):
            r = Z[j]; ref = [k for k, w in enumerate(A) if w["filt"] == r["filt"] and nt[k] != nt[j] and np.hypot(*(nm[k] - nm[j])) >= 6 and abs((w["c0"][0] - r["c0"][0])) < .28 and abs(w["c0"][1] - r["c0"][1]) < .14]
            ref = sorted(ref, key=lambda k: (abs(A[k]["c0"][0] - r["c0"][0]) + abs(A[k]["c0"][1] - r["c0"][1])) + .02 * A[k]["sig"] / r["sig"])[:NREF]; keep[j] = len(ref) >= 2; s.nref[j] = len(ref)
            if len(ref) < 2: continue
            sky = base @ torch.as_tensor(r["inv"], device=DEV); num = torch.zeros((ny, nx), device=DEV); den = torch.zeros_like(num); cnt = torch.zeros_like(num)
            for k in ref:
                w = A[k]; Fk = flux(k); ex = sky[..., 0] * np.cos(np.radians(w["c0"][1])) / np.cos(np.radians(r["c0"][1])) + (r["c0"][0] - w["c0"][0]) * np.cos(np.radians(w["c0"][1])) * 3.6; ey = sky[..., 1] + (r["c0"][1] - w["c0"][1]) * 3.6
                V = torch.stack([torch.ones_like(ex), ex, ey, ex * ex, ex * ey, ey * ey, ex**3, ex * ex * ey, ex * ey * ey, ey**3], -1) @ torch.as_tensor(w["cf"], device=DEV)
                g = torch.stack([V[..., 0] / (nx - 1) * 2 - 1, V[..., 1] / (ny - 1) * 2 - 1], -1)[None].float(); im = torch.stack([T(Fk), torch.as_tensor(np.isfinite(Fk), device=DEV, dtype=torch.float32)])[None]
                q = torch.nn.functional.grid_sample(im, g, mode="bilinear", padding_mode="zeros", align_corners=True)[0]; ok = (q[1] > .99).float(); wt = ok / w["sig"] ** 2; num += q[0] * wt; den += wt; cnt += ok
            tm = num / den.clamp_min(1e-12); D = T(flux(j)) - tm; var = r["sig"] ** 2 + 1 / den.clamp_min(1e-12) + (TERR * tm) ** 2; good = (cnt >= 2) & torch.as_tensor(np.isfinite(flux(j)), device=DEV) & (tm.abs() < TMAX * r["sig"])
            sn = torch.where(good, D / var.sqrt(), torch.nan); v = sn[::5, ::5]; v = v[torch.isfinite(v)]; med = v.median(); mad = 1.4826 * (v - med).abs().median(); sn = (sn - med) / mad; sn = local(sn); S[j] = sn.cpu().numpy().astype(np.float16); s.sig_eff[j] = float((var.sqrt()[good]).median() * mad)
        s.S = S; s.ok = np.array(keep); s.sig_eff = np.array(s.sig_eff); m = s.q["mag146"]; s.a = np.array([0 if not np.isfinite(e) else 10 ** (-.4 * (m + COL[r["filt"]] - 31.4)) / e for e, r in zip(s.sig_eff, Z)])
        cache.clear()
        torch.cuda.empty_cache(); s.expect = float(np.sqrt((s.a**2).sum()))
        log(f"{s.q['id']}: {len(Z)} detectors, {int(s.ok.sum())} with a template (median {np.median(s.nref):.0f} images), {len(set(s.night[s.ok]))} nights, expected score {s.expect:.1f}, inverse error {max(r['inverr'] for r in Z):.0f} mas, star scatter {np.median([r['scat'] for r in Z]):.3f}, fwhm {np.median([r['fwhm'] for r in Z]):.2f}")
    def refocus(s, p, C):
        """same images, another region of orbits (after a fit in the other season)"""
        s.p, s.C = np.array(p), np.array(C); s.M, s.amp = grid.modes(s.p, s.C, s.B, s.ut, s.ob, s.R); s.act = [k for k in range(6) if 3 * s.amp[k] > 0.05] or [0]; s.nom = o.path(s.p, s.B, s.ut, s.ob, s.R)[0][s.ui]; ac = getattr(s, "across", None); s.setpoly(); s.across = s.across if ac is None else ac
    def feats(s, u): return np.stack([np.prod(u[:, list(c)], 1) if c else np.ones(len(u)) for c in s.mon], 1)
    def setpoly(s, rad=4.2, deg=3):
        n = len(s.act); s.mon = [c for d in range(deg + 1) for c in itertools.combinations_with_replacement(range(n), d)]; rng = np.random.default_rng(5); v = rng.normal(size=(500, n)); v *= rad * rng.random((500, 1)) ** (1 / n) / np.linalg.norm(v, axis=1)[:, None]
        W = o.path(s.p + v @ s.M[:, s.act].T, s.B, s.ut, s.ob, s.R)[:, s.ui]; X = s.feats(v); P = np.concatenate([s.to_pix(r, W[:, j]) for j, r in enumerate(s.Z)], 1); c = np.linalg.lstsq(X[:350], P[:350], rcond=None)[0]; e = abs(X[350:] @ c - P[350:]).max(); s.pc = c.reshape(len(c), -1, 2).transpose(1, 0, 2); s.polyerr = e * .263
        if s.polyerr >= 0.06 and deg < 5: return s.setpoly(rad, deg + 1)  # wide regions need one more order
        assert s.polyerr < 0.06, s.polyerr
        if hasattr(s, "dp"): return  # the shift's effect on pixels does not depend on the orbit
        # pixel shift for a constant shift on the sky (arcsec), and the direction across the motion
        s.dp = np.array([[s.to_pix(r, s.nom[j] + d) - s.to_pix(r, s.nom[j]) for d in np.eye(2)] for j, r in enumerate(s.Z)]).reshape(len(s.Z), 2, 2); k = s.nom[-1] - s.nom[0]; c = np.cov((W[:, len(s.Z) // 2]).T); w, V = np.linalg.eigh(c); s.across = V[:, 0]
    def grid(s, nsig=3.0, tol=grid.TOL):
        A = s.amp[s.act]; use = [k for k in range(len(A)) if nsig * A[k] > .25 * tol]; half = tol / np.sqrt(max(len(use), 1)); ax = [grid.axis(nsig, A[k], half) if k in use else np.zeros(1) for k in range(len(A))]
        X = [torch.as_tensor(a, device=DEV, dtype=torch.float32) for a in ax]; ok = []; U = []
        for a in X[0].split(max(1, int(4e6 // np.prod([len(x) for x in X[1:]])))):  # the box in slices, cut to the ball at once: same orbits in the same order, little memory
            V = torch.cartesian_prod(a, *X[1:]).reshape(-1, len(A)); U.append(V[(V**2).sum(1) <= (nsig + .4) ** 2])
        U = torch.cat(U)
        D8 = dict(device=DEV, dtype=torch.float64); M, p0, B = torch.as_tensor(s.M[:, s.act].T.copy(), **D8), torch.as_tensor(s.p, **D8), torch.as_tensor(s.B, **D8)
        for c in U.split(1000000):  # orbit.energy on the graphics card
            p = p0 + c.double() @ M; x = torch.stack([p[:, 0], p[:, 1], torch.ones_like(p[:, 0])], 1) / p[:, 2:3] @ B; v = p[:, 3:6] / p[:, 2:3] @ B; ok.append((v**2).sum(1) / 2 - o.MTOT / x.norm(dim=1) < 0)
        return U[torch.cat(ok)]
    def load(s):
        J = np.where(s.ok)[0]; s.T = torch.empty((len(J), *s.S[J[0]].shape), dtype=torch.float16, device=DEV); s.J = J  # one block, so that small sets of orbits read all detectors at once
        for k, j in enumerate(J): s.T[k] = torch.as_tensor(np.array(s.S[j]), device=DEV); s.S[j] = True  # the copy in main memory is not needed any more
        at = {j: k for k, j in enumerate(J)}; s.G = [s.T[at[j]] if j in at else None for j in range(len(s.S))]; s.nights = sorted(set(s.night[s.ok])); s.Jn = torch.as_tensor([s.nights.index(n) for n in s.night[J]], device=DEV)
    def free(s): s.G = s.T = None; torch.cuda.empty_cache()
    def fast(s, u, pc, sh):
        """per-night z and information of a few orbits: the same sums as in score(), all detectors at once"""
        X = torch.stack([u[:, list(c)].prod(1) if c else torch.ones(len(u), device=DEV) for c in s.mon], 1); P = torch.einsum("nm,jmp->jnp", X, pc[s.J]) + sh[s.J][:, None]; ny, nx = s.T.shape[1:]; x, y = P[..., 0], P[..., 1]
        ins = (x > 1) & (x < nx - 2) & (y > 1) & (y < ny - 2); x, y = x.clamp(1, nx - 3), y.clamp(1, ny - 3); ix, iy = x.long(), y.long(); fx, fy = x - ix, y - iy; k = torch.arange(len(s.J), device=DEV)[:, None]
        v = s.T[k, iy, ix].float() * (1 - fx) * (1 - fy) + s.T[k, iy, ix + 1].float() * fx * (1 - fy) + s.T[k, iy + 1, ix].float() * (1 - fx) * fy + s.T[k, iy + 1, ix + 1].float() * fx * fy; g = ins & torch.isfinite(v); w = torch.as_tensor(s.a[s.J], device=DEV, dtype=torch.float32)[:, None]
        a = torch.zeros((len(s.nights), len(u)), device=DEV).index_add_(0, s.Jn, torch.where(g, v.clamp(-CLIP, CLIP) * w, 0.)); b = torch.zeros_like(a).index_add_(0, s.Jn, g * w * w); return torch.where(b > 0, a / b.clamp_min(1e-12).sqrt(), 0.).clamp(-NCLIP, NCLIP), b
    def score(s, U, shift=(0., 0.), full=False, chunk=750000, skip=None):
        """score of each orbit; with full: also per-night values"""
        out, cov = [], []; pc = torch.as_tensor(s.pc, device=DEV, dtype=torch.float32); sh = torch.as_tensor(np.einsum("jkp,k->jp", s.dp, np.asarray(shift, float)), device=DEV, dtype=torch.float32); Nn = []
        if len(U) <= 300000 and skip is None:
            for u in U.split(max(1, 6000000 // len(s.J))):
                z, b = s.fast(u, pc, sh); den = b.sum(0); out.append(torch.where(((b > 0).sum(0) >= MINN), (z * b.sqrt()).sum(0) / den.clamp_min(1e-12).sqrt(), torch.full_like(den, -9.))); Nn.append(torch.stack([z, b])) if full else None
            return (torch.cat(out), torch.cat(Nn, 2)) if full else torch.cat(out)
        for u in U.split(chunk):
            X = torch.stack([u[:, list(c)].prod(1) if c else torch.ones(len(u), device=DEV) for c in s.mon], 1); num = torch.zeros(len(u), device=DEV); den = torch.zeros_like(num); nn = torch.zeros_like(num); wt = torch.zeros_like(num); per = []
            for n in s.nights:
                if skip is not None and n in skip: continue
                a = torch.zeros_like(num); b = torch.zeros_like(num)
                for j in np.where((s.night == n) & s.ok)[0]:
                    P = X @ pc[j] + sh[j]; m = s.G[j]; ny, nx = m.shape; x, y = P[:, 0], P[:, 1]; ins = (x > 1) & (x < nx - 2) & (y > 1) & (y < ny - 2); x, y = x.clamp(1, nx - 3), y.clamp(1, ny - 3); ix, iy = x.long(), y.long(); fx, fy = x - ix, y - iy
                    v = m[iy, ix].float() * (1 - fx) * (1 - fy) + m[iy, ix + 1].float() * fx * (1 - fy) + m[iy + 1, ix].float() * (1 - fx) * fy + m[iy + 1, ix + 1].float() * fx * fy; g = ins & torch.isfinite(v); w = float(s.a[j]); a += torch.where(g, v.clamp(-CLIP, CLIP) * w, 0.); b += g * w * w
                z = torch.where(b > 0, a / b.clamp_min(1e-12).sqrt(), 0.).clamp(-NCLIP, NCLIP); num += z * b.sqrt(); den += b; nn += b > 0; per.append(torch.stack([z, b])) if full else None
            sc = torch.where((nn >= MINN), num / den.clamp_min(1e-12).sqrt(), torch.full_like(num, -9.)); out.append(sc)
            if full: Nn.append(torch.stack(per, 1))
        return (torch.cat(out), torch.cat(Nn, 2)) if full else torch.cat(out)
    def peaks(s, U, sc, n=10, sep=2.0, shift=(0., 0.)):
        """the best separate peaks: more than sep arcsec apart in at least one exposure"""
        k = torch.topk(sc, min(60000, len(sc))).indices; u = U[k].double().cpu().numpy(); v = sc[k].cpu().numpy(); X = s.feats(u); P = np.einsum("nt,jtp->njp", X, s.pc[::max(1, len(s.pc) // 12)]) * .263; got = []
        alive = np.ones(len(u), bool)
        for i in range(len(u)):
            if not alive[i]: continue
            got.append((float(v[i]), u[i].tolist())); alive &= np.hypot(*(P - P[i]).transpose(2, 0, 1)).max(1) > sep
            if len(got) == n or not alive.any(): break
        return got
    def refine(s, u0, shift=(0., 0.), n=60000, seed=1):
        """posterior about a peak: image likelihood (half the score squared) times the Roman prior; returns best u, parameters, covariance, best score"""
        rng = np.random.default_rng(seed); A = s.amp[s.act]; c, sd = np.array(u0, float), np.minimum(0.8 / np.maximum(A, 1e-9), 1.0); sg = np.diag(sd**2)
        for it in range(7):
            sg = (sg + sg.T) / 2 + np.diag((1e-4 * sd) ** 2); L = np.linalg.cholesky(sg); f = 1.5 if it < 6 else 1.2; e = rng.normal(size=(n, len(c))); e[0] = 0; x = c + f * e @ L.T; sc = s.score(torch.as_tensor(x, device=DEV, dtype=torch.float32), shift).double().cpu().numpy(); lp = .5 * np.maximum(sc, 0) ** 2 - .5 * (x**2).sum(1); lq = -.5 * (e**2).sum(1); w = np.exp((lp - lp.max()) - (lq - lq[lp.argmax()])); w[~np.isfinite(w)] = 0
            w = np.minimum(w, np.sort(w)[-20]); w /= w.sum(); m = w @ x; sg = (x - m).T @ (w[:, None] * (x - m)); c = m
        i = lp.argmax(); Mx = s.M[:, s.act]; rest = [k for k in range(6) if k not in s.act]; Cn = Mx @ sg @ Mx.T + s.M[:, rest] @ s.M[:, rest].T; return x[i], s.p + Mx @ m, Cn, float(sc[i])

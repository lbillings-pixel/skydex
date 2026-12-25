"""Forced photometry of accepted objects in the images of unused exposures (amendment A4).
usage: forced.py plan <table.npz> <checks.json> <linked cat dir> <held-out cat dir> <held_final.json> <objects.csv> <plan.json>
       forced.py fetch <loop/tools> <plan.json> <linked cat dir> <held-out cat dir> <cut-out dir>
       forced.py measure <plan.json> <cut-out dir> <out.json> [targets]
       forced.py simulate <plan.json> <cut-out dir>          (invented cut-outs, to try the code)
plan reads catalogues only. measure without a fourth argument "targets" does everything except look at the objects' own places."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = str(Path(__file__).resolve().parent); sys.path.insert(0, HERE)
ASKED = ["R1400-S107", "R1400-S120", "R1400-S121", "R1400-S125", "R1400-S129"]
MISSED = ["R1400-S070", "R1400-S073", "R1400-S081", "R1400-S094", "R1400-S104"]
NFOUND = 5                                        # found objects: the faintest with 2 or more unused exposures
COL = {"61F087": 0.0, "61F146": -0.35, "62F087": 0.0, "62F146": -0.35, "72F129": -0.3, "72F106": -0.1, "73F129": -0.3}   # as in plant.py
SCAT = 0.15                                       # mag, rotation and colour, drawn for each invented object
ALIGN = 0.015                                     # arcsec, alignment error added to the prediction error
HALF = 350                                        # half side of the cut-out, pixels
NBLANK, PFALSE, RECOVER = 4000, 0.002, 0.95       # blank places drawn, false rate that sets the threshold, recovery needed for "absent"
FLUX = (0.4, 2.5)                                 # allowed ratio of measured to catalogue flux for "present"
OS, RP = 4, 5                                     # PSF oversampling; radius of the PSF fit, pixels


def clearance(ab, semi):
    """arcsec that must separate the path from a fixed source"""
    r = 0.30 + 3.0 * max(semi - 0.06, 0) + (0.15 * (24.5 - ab) if ab < 24.5 else 0); return float(min(max(r, 0.30), 6.0))


def level(P, fixed):
    """0: no fixed source within its clearance of the path; 1: one is, but not on top of it: usable with a template; 2: unusable"""
    q = (np.hypot(P[:, None, 0] - fixed[None, :, 0], P[:, None, 1] - fixed[None, :, 1]) / fixed[None, :, 2]).min(); d = np.hypot(P[:, None, 0] - fixed[None, :, 0], P[:, None, 1] - fixed[None, :, 1]).min()
    return 0 if q > 1 else 1 if q > 0.35 and d > 0.10 else 2


def nearby(P, fixed):
    """the fixed sources within their clearance of the path: lowest distance / clearance, largest clearance"""
    q = np.hypot(P[:, None, 0] - fixed[None, :, 0], P[:, None, 1] - fixed[None, :, 1]).min(0) / fixed[:, 2]; k = q <= 1; return (float(q[k].min()), float(fixed[k, 2].max())) if k.any() else (1.0, 0.0)


def rows_without_psf(path):
    """sources without a PSF fit (bright, saturated or extended): window centroid and flux of the segment"""
    import pyarrow.parquet as pq
    from load import tan
    t = pq.read_table(path, columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "ra_centroid_win", "dec_centroid_win", "segment_flux", "semimajor"]); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names}
    k = ~(np.isfinite(c["ra_psf"]) & np.isfinite(c["dec_psf"]) & (c["psf_flux"] > 0) & (c["psf_flux_err"] > 0)) & np.isfinite(c["ra_centroid_win"] + c["dec_centroid_win"]) & (c["segment_flux"] > 0); x, y = tan(c["ra_centroid_win"][k], c["dec_centroid_win"][k])
    return np.c_[x, y, c["segment_flux"][k], c["segment_flux"][k] * np.nan, c["semimajor"][k], c["semimajor"][k] * np.nan]


def quad(dx, dy):
    return np.stack([np.ones_like(dx), dx, dy, dx * dx, dx * dy, dy * dy], -1)


def plan(a):
    sys.argv = ["x", *a[:4], "none"]
    import heldout as h
    from scipy.spatial import cKDTree
    from scipy.stats import norm
    h.COLS += ["x_psf", "y_psf"]
    Z = np.load(a[0]); C = json.load(open(a[1])); O = {o["id"]: o for o in csv.DictReader(open(a[5]))}; E = {e["file"]: e for e in h.exposures()}
    H = json.load(open(a[4])); EP = ["61F087", "61F146", "62F087", "62F146", "72F129", "72F106"]; T = h.T
    ident = lambda q: min(O.values(), key=lambda r: abs(float(r["ra_deg"]) - q["ra"]) + abs(float(r["dec_deg"]) - q["dec"]))["id"]
    HH = {ident(q): q for q in H if q["set"] == "search" and len(q["exposures"]) >= 2}
    found = sorted((k for k, q in HH.items() if any(e["hit"] for e in q["exposures"])), key=lambda k: -HH[k]["mag"])[:NFOUND]
    sn = Z["psf_flux"] / Z["psf_flux_err"]; out = []
    for name, kind in [(k, "asked") for k in ASKED] + [(k, "missed") for k in MISSED] + [(k, "found") for k in found]:
        q, o = HH[name], O[name]; r = min(C, key=lambda r: abs(r["ra"] - q["ra"]) + abs(r["dec"] - q["dec"])); i = np.array(r["rows"]); Cv, F = h.fits(i)

        def track(t):
            tt = t - h.L.tref; ob = (h.observer([t])[0] - h.O0)[0]
            return np.array([[f[0][0] + f[0][1] * tt - g * ob[0], f[1][0] + f[1][1] * tt - g * ob[1]] for _, g, f in F]), float(np.sqrt(np.array([1, tt]) @ Cv @ np.array([1, tt])))
        CT = np.array([np.median(track(E[z["file"]]["t"])[0], 0) for z in q["exposures"]]); far = lambda u: np.hypot(u[:, None, 0] - CT[None, :, 0], u[:, None, 1] - CT[None, :, 1]).min(1)   # the object's places at the unused exposures
        # every source of the searched exposures within 120 arcsec of them, on the common frame, the object's own detections left out.
        # Fixed: seen in 2 or more exposures. (The table all.npz holds only sources without a counterpart, so the catalogues are read.)
        S = []
        for m, (e, p) in enumerate(zip(h.X, h.PX)):
            if far(p.mean(0)[None])[0] > 700: continue
            f = str(h.linked / (e["file"] + ".parquet")); c = h.table(f); W = np.r_[np.c_[c["x"], c["y"], c["psf_flux"], c["psf_flux_err"], c["semimajor"], c["psf_gof"]], rows_without_psf(f)]; W[:, :2] -= np.array(e["off_mas"]) / 1000; u = W[:, :2]; k = far(u) < 120
            for v in i[Z["img"][i] == m]: k &= np.hypot(u[:, 0] - T["x"][v], u[:, 1] - T["y"][v]) > 0.03
            if k.any(): S.append(np.c_[W[k], np.full(k.sum(), m)])
        S = np.concatenate(S); kt = cKDTree(S[:, :2]); lab = np.zeros(len(S), bool); fixed, ref = [], []
        for j in np.argsort(-S[:, 2]):
            if lab[j]: continue
            g = np.array([v for v in kt.query_ball_point(S[j, :2], 0.12) if not lab[v]]); lab[g] = True
            if len(set(S[g, 6])) >= 2:
                fixed.append([*np.median(S[g, :2], 0).tolist(), clearance(float(31.4 - 2.5 * np.log10(np.median(S[g, 2]))), float(np.nanmedian(S[g, 4])))])
                if np.median(S[g, 2] / S[g, 3]) > 20 and np.median(abs(S[g, 5])) < 3: ref.append(fixed[-1][:2])
        tree = cKDTree(np.array(ref))
        fixed = np.array(fixed); clear = lambda P: level(P, fixed) == 0
        # brightness allowed by the search itself, non-detections included
        fg = np.linspace(2, 200, 1981) * 1.0; L = np.zeros(len(fg)); nd = 0
        for m, (e, p) in enumerate(zip(h.X, h.PX)):
            if abs(p[:, 0].mean() - r["x"]) > 500 or abs(p[:, 1].mean() - r["y"]) > 500: continue
            P, _ = track(e["t"]); c0 = P[len(P) // 2]
            if not h.inside(p.mean(0) + (p - p.mean(0)) * 0.985, c0[:1], c0[1:])[0]: continue
            f = fg * 10 ** (-0.4 * COL[EP[e["epoch"]]]); d = i[Z["img"][i] == m]; k = (Z["img"] == m) & (sn < 10); sg = float(np.median(Z["psf_flux_err"][k]))
            if len(d): L += norm.logpdf(float(T["psf_flux"][d[0]]), f, np.hypot(sg, 0.08 * f))
            elif clear(P): nd += 1; L += np.log(1 - 0.93 * norm.cdf((f - 4.5 * sg) / np.hypot(sg, 0.08 * f)))
        ok = fg[L > L.max() - 2.71 / 2]; flo, fml = float(ok.min()), float(fg[L.argmax()]); ex = []
        for z in q["exposures"]:
            e = E[z["file"]]; P, sp = track(e["t"]); c = h.table(e["path"]); b = np.where((c["psf_flux"] > 20 * c["psf_flux_err"]) & (abs(c["psf_gof"]) < 3))[0]
            d, j = tree.query(np.c_[c["x"], c["y"]][b], distance_upper_bound=0.08); m = np.isfinite(d); off = np.median(np.c_[c["x"], c["y"]][b][m] - tree.data[j[m]], 0) if m.sum() >= 3 else np.zeros(2)
            sg = float(np.median(c["psf_flux_err"][(c["psf_flux"] / c["psf_flux_err"]) < 10])); band = 10 ** (-0.4 * COL[e["epoch"]])
            ex.append(dict(file=z["file"], hit=z["hit"], track=P.round(4).tolist(), sp=round(sp, 4), level=level(P, fixed), sigma=round(sg, 3), band=band, nalign=int(m.sum()), **pixmap(c, off, np.median(P, 0))))
        tp = []
        if any(e["level"] == 1 for e in ex):   # templates: pass 72 images in F129, taken when the object was elsewhere; the two in which it is deepest inside
            for e, p in zip(h.X, h.PX):
                if EP[e["epoch"]] != "72F129": continue
                q0 = [np.array(v["track"]) for v in ex if v["level"] == 1 and "f129" in v["file"]]
                if not q0 or not h.inside(p.mean(0) + (p - p.mean(0)) * 0.94, np.concatenate(q0)[:, 0], np.concatenate(q0)[:, 1]).all(): continue
                if min(np.hypot(*(track(e["t"])[0] - v).T).min() for v in q0) < 3: continue
                ct = np.concatenate(q0).mean(0); tp.append((float(np.hypot(*(p.mean(0) - ct))), dict(file=e["file"], **pixmap(h.table(str(h.linked / (e["file"] + ".parquet"))), np.array(e["off_mas"]) / 1000, ct))))
        tp = [v for _, v in sorted(tp, key=lambda v: v[0])[:2]]
        for e in ex: e["use"] = e["nalign"] >= 3 and (e["level"] == 0 or (e["level"] == 1 and "f129" in e["file"] and len(tp) > 0))
        u = [e for e in ex if e["use"]]; w = lambda f: float(np.sqrt(sum((f * e["band"] / e["sigma"]) ** 2 / (1 + (1 / len(tp) if e["level"] else 0)) for e in u)))
        length = max((float(np.hypot(*np.ptp(np.array(e["track"]), 0))) for e in ex)); fcat = float(10 ** (0.4 * (31.4 - q["mag"])))
        out.append(dict(id=name, kind=kind, x=r["x"], y=r["y"], mag=q["mag"], fcat=fcat, fml=fml, flow=flo, fixed=fixed.round(3).tolist(), exposures=ex, templates=tp)); assert all(len(fixed[np.hypot(*(fixed[:, :2] - v).T) < 60]) > 50 for v in CT)
        print(name, kind, "AB %.2f" % q["mag"], "epochs", o["n_epochs"], "undetected in search", nd, "| F087 flux: catalogue median %.1f best %.1f lowest %.1f" % (fcat, fml, flo), "| exposures", len(ex), "levels", [e["level"] for e in ex], "templates", len(tp), "used", len(u), "| path %.2f arcsec, sp %.3f, align %s, map rms px %s" % (length, ex[0]["sp"], [e["nalign"] for e in ex], [e["rms"] for e in ex + tp]), "| S/N expected %.1f, at lowest %.1f" % (w(fml), w(flo)))
    json.dump(out, open(a[6], "w")); need = files(out); print("images", len(need), "GB", round(len(need) * 0.214, 1))


def files(R):
    """images needed: used exposures of objects with 2 or more, and their templates"""
    n = {}
    for r in R:
        u = [e for e in r["exposures"] if e["use"]]
        if len(u) < 2: continue
        for e in u + (r["templates"] if any(e["level"] == 1 for e in u) else []): n.setdefault(e["file"], []).append((r["id"], e))
    return n


def pixmap(c, off, ct):
    """common frame (arcsec) to pixels, quadratic, from the image's own catalogue"""
    dx, dy = c["x"] - off[0] - ct[0], c["y"] - off[1] - ct[1]; k = np.where((np.hypot(dx, dy) < 120) & (c["psf_flux"] > 10 * c["psf_flux_err"]) & np.isfinite(c["x_psf"] + c["y_psf"]))[0]; F = quad(dx[k] / 60, dy[k] / 60); m = np.ones(len(k), bool)
    for _ in range(4):
        q = np.linalg.lstsq(F[m], np.c_[c["x_psf"], c["y_psf"]][k][m], rcond=None)[0]; d = np.hypot(*(np.c_[c["x_psf"], c["y_psf"]][k] - F @ q).T); m = d < max(3 * np.median(d[m]), 0.05)
    return dict(off=np.round(off, 4).tolist(), centre=[float(v) for v in ct], pix=q.tolist(), rms=round(float(np.sqrt((d[m] ** 2).mean())), 3), nmap=int(m.sum()))


def topix(e, x, y):
    return quad((np.asarray(x) - e["centre"][0]) / 60, (np.asarray(y) - e["centre"][1]) / 60) @ np.array(e["pix"])


def corner(e):
    x, y = topix(e, *e["centre"]); return int(round(x)) - HALF, int(round(y)) - HALF


def fetchall(a):
    sys.path.insert(0, a[0]); import asdf; import fetch; import pyarrow.parquet as pq
    R = json.load(open(a[1])); out = Path(a[4]); out.mkdir(parents=True, exist_ok=True)
    for f, w in files(R).items():
        if (out / (f + ".npz")).exists(): continue
        im = out / (f + "_cal.asdf"); fetch.download("https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name=" + f + "_cal.asdf", im)
        with asdf.open(im, memmap=False, lazy_load=True) as z:
            d, er, dq = (np.array(z["roman"][k]) for k in ("data", "err", "dq"))
        S = {}
        for n, e in w:
            x0, y0 = corner(e)
            for k, v, fill in (("data", d, np.nan), ("err", er, np.nan), ("dq", dq, 1)):
                c = np.full((2 * HALF + 1,) * 2, fill, np.uint32 if k == "dq" else np.float32); ya, yb, xa, xb = max(y0, 0), min(y0 + 2 * HALF + 1, v.shape[0]), max(x0, 0), min(x0 + 2 * HALF + 1, v.shape[1])
                c[ya - y0:yb - y0, xa - x0:xb - x0] = v[ya:yb, xa:xb]; S[f"{n}_{k}"] = c
        p = Path(a[2]) / (f + ".parquet"); p = p if p.exists() else Path(a[3]) / (f + ".parquet"); st = stars(pq.read_table(p, columns=["x_psf", "y_psf", "psf_flux", "psf_flux_err", "psf_gof", "sharpness", "semimajor", "is_extended"]), d.shape)
        S["star_xyf"] = st; S["star_img"] = np.array([d[int(round(y)) - 15:int(round(y)) + 16, int(round(x)) - 15:int(round(x)) + 16] for x, y, _ in st], np.float32).reshape(-1, 31, 31)
        np.savez_compressed(out / (f + ".npz"), **S); im.unlink(); print(f, d.shape, "stars", len(st), "objects", [n for n, _ in w], flush=True)


def stars(t, shape):
    c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names}; xy = np.c_[c["x_psf"], c["y_psf"]]; ok = np.isfinite(xy.sum(1)) & (c["psf_flux"] > 0); sn = c["psf_flux"] / c["psf_flux_err"]
    k = np.where(ok & (sn > 40) & (c["psf_flux"] < 10 ** (0.4 * (31.4 - 18.5))) & (c["psf_gof"] < 1.2 + (sn / 40) ** 2) & (c["sharpness"] > 0.2) & (c["sharpness"] < 1.0) & (c["is_extended"] == 0) & (xy > 20).all(1) & (xy < shape[0] - 21).all(1))[0]; out = []
    for i in k:
        d = np.hypot(*(xy - xy[i]).T); j = ok & (d > 0.5) & (d < 13)
        if not (c["psf_flux"][j] > 0.01 * c["psf_flux"][i]).any(): out.append([*xy[i], c["psf_flux"][i]])
    return np.array(out).reshape(-1, 3)


R2 = np.hypot(*np.mgrid[-15:16, -15:16]); RING = (R2 >= 8) & (R2 <= 14)


def whole(z):
    """stars without a dead pixel in the part that is fitted"""
    S, I = z["star_xyf"], z["star_img"]; k = np.isfinite(I[:, 15 - RP - 1:17 + RP, 15 - RP - 1:17 + RP]).all((1, 2)); return S[k], I[k]


def epsf(D, names):
    """PSF on a grid of 1/OS pixel, in units of catalogue flux; and the flux scale of each image"""
    n = (2 * RP + 1) * OS + 1; U, V, W, zp = [], [], [], {}
    for f in names:
        S, I = whole(D[f]); b = np.array([np.nanmedian(i[RING]) for i in I]); ap = np.array([np.nansum((i - q)[R2 <= 4]) for i, q in zip(I, b)]); q = ap / S[:, 2]; zp[f] = float(np.median(q)); g = abs(q / zp[f] - 1) < 0.08
        for (x, y, fl), i, q in zip(S[g], I[g], b[g]):
            yy, xx = np.mgrid[-15:16, -15:16]; u = xx + round(x) - x; v = yy + round(y) - y; k = (abs(u) < RP + 0.6) & (abs(v) < RP + 0.6); U.append(u[k]); V.append(v[k]); W.append(((i - q) / fl / zp[f])[k])
    U, V, W = map(np.concatenate, (U, V, W)); iu, iv = np.rint(U * OS).astype(int) + n // 2, np.rint(V * OS).astype(int) + n // 2; ok = (iu >= 0) & (iu < n) & (iv >= 0) & (iv < n) & np.isfinite(W); key = iv[ok] * n + iu[ok]; o = np.argsort(key, kind="stable"); key, w = key[o], W[ok][o]; s = np.searchsorted(key, np.arange(n * n + 1))
    P = np.array([np.median(w[s[i]:s[i + 1]]) if s[i + 1] > s[i] else 0 for i in range(n * n)]).reshape(n, n); return P, zp, int(np.diff(s).min())


def kernel(P, a, b):
    """PSF in the pixels around the integer place for a source shifted by (a, b) / OS pixel"""
    c = P.shape[0] // 2; i = np.arange(-RP, RP + 1) * OS; K = P[np.ix_(np.clip(c + i - b, 0, 2 * c), np.clip(c + i - a, 0, 2 * c))].copy(); K[np.hypot(*np.mgrid[-RP:RP + 1, -RP:RP + 1]) > RP] = 0; return K


def fluxmap(d, er, dq, P, zp):
    """PSF flux and its error (catalogue units) at every 1/OS pixel"""
    from scipy.ndimage import correlate, median_filter
    bad = ~np.isfinite(d) | ((dq & 1) > 0) | ~np.isfinite(er); d = np.where(bad, np.nanmedian(d[~bad]), d).astype(float); bg = median_filter(d, footprint=RING[1:-1, 1:-1], mode="nearest"); g = np.where(bad, 0, (d - bg) / zp); m = (~bad).astype(float); v = float(np.median((er[~bad] / zp) ** 2)); n = d.shape[0]
    F = np.full((n * OS, n * OS), np.nan, np.float32); Q = F.copy()
    for a in range(OS):
        for b in range(OS):
            K = kernel(P, a, b); den = correlate(m, K ** 2, mode="constant"); num = correlate(g, K, mode="constant"); z = den > 0.7 * (K ** 2).sum(); F[b::OS, a::OS] = np.where(z, num / np.maximum(den, 1e-12), np.nan); Q[b::OS, a::OS] = np.sqrt(v / np.maximum(den, 1e-12))
    return F, Q


def response(P):
    """flux measured by the filter at a distance (1/OS pixel) from a source of flux 1, mean over pixel phases"""
    H = 3 * OS; out = np.zeros((2 * H + 1,) * 2); c = P.shape[0] // 2; n = np.zeros_like(out); y, x = np.mgrid[-RP:RP + 1, -RP:RP + 1]
    for a in range(OS):
        for b in range(OS):
            K = kernel(P, a, b); den = (K ** 2).sum()
            for q in range(-H, H + 1):
                for p in range(-H, H + 1):
                    iy, ix = c + y * OS - b - q, c + x * OS - a - p; ok = (iy >= 0) & (iy <= 2 * c) & (ix >= 0) & (ix <= 2 * c); out[q + H, p + H] += (K[ok] * P[iy[ok], ix[ok]]).sum() / den; n[q + H, p + H] += 1
    return out / n


def at(M, e, x, y):
    p = (topix(e, x, y) - np.array(corner(e))) * OS; i = np.rint(p).astype(int); ok = ((i >= 0) & (i < M.shape[0])).all(-1); i = np.where(ok[..., None], i, 0); return np.where(ok, M[i[..., 1], i[..., 0]], np.nan)


def combine(F, S, B):
    """F, S: flux and error [exposure, ...]; B: band factor. Combined F087 flux, its S/N, zero where one exposure alone makes the signal or disagrees with the others"""
    B = B.reshape((-1,) + (1,) * (F.ndim - 1)); w = B ** 2 / S ** 2; c = F * B / S ** 2; bad = ~np.isfinite(c); c = np.where(bad, 0, c); w = np.where(bad, 0, w); W, N = w.sum(0), c.sum(0); f = N / np.maximum(W, 1e-12); T = N / np.sqrt(np.maximum(W, 1e-12))
    k = c.argmax(0)[None]; t = lambda v: np.take_along_axis(v, k, 0)[0]; wr = np.maximum(W - t(w), 1e-12); fr = (N - t(c)) / wr; rest = fr * np.sqrt(wr); wk = np.maximum(t(w), 1e-12)
    same = abs(t(c) / wk - fr) < 3.5 * np.sqrt(1 / wk + 1 / wr + (0.25 * fr) ** 2)   # a cosmic ray or defect shows in one exposure only
    return f, np.where((rest >= 1.5) & same & ((~bad).sum(0) >= 2), T, 0)


def measure(a):
    R = json.load(open(a[0])); need = files(R); D = {f: np.load(Path(a[1]) / (f + ".npz")) for f in need}; look = len(a) > 3 and a[3] == "targets"; rng = np.random.default_rng(1404); PS, zp, res = {}, {}, []
    for b in ("f106", "f129"):
        n = [f for f in need if b in f]
        if not n: continue
        P, z, low = epsf(D, n); zp.update(z); PS[b] = (P, response(P)); q = []
        for f in n:
            for (x, y, fl), i in zip(*whole(D[f])):
                bg = np.nanmedian(i[RING]); g = (i - bg)[15 - RP:16 + RP, 15 - RP:16 + RP] / z[f]; K = kernel(P, 0, 0) * 0; u, v = round(OS * (x - round(x))), round(OS * (y - round(y))); K = kernel(P, u, v); q.append((K * g).sum() / (K ** 2).sum() / fl)
        q = np.array(q); print(b, "images", len(n), "stars", len(q), "fewest samples in a PSF cell", low, "| our flux / catalogue flux of the stars: median %.3f, scatter %.3f" % (np.median(q), 1.4826 * np.median(abs(q - np.median(q)))), "| PSF sum %.2f, peak pixel %.2f" % (P.sum() / OS ** 2, P.max()), flush=True); PS[b] += (float(np.median(q)),)
    for r in R:
        u = [e for e in r["exposures"] if e["use"]]; rec = dict(id=r["id"], kind=r["kind"], mag=r["mag"], fcat=r["fcat"], fml=r["fml"], flow=r["flow"], exposures=len(r["exposures"]), used=len(u), with_template=sum(e["level"] == 1 for e in u))
        if len(u) < 2: res.append(dict(rec, verdict="undecided", why="fewer than 2 usable exposures")); print(rec, "undecided", flush=True); continue
        M = {}
        for e in u + (r["templates"] if any(e["level"] == 1 for e in u) else []):
            z = D[e["file"]]; b = e["file"][-4:]; F, Q = fluxmap(z[r["id"] + "_data"], z[r["id"] + "_err"], z[r["id"] + "_dq"], PS[b][0], zp[e["file"]]); M[e["file"]] = (F / PS[b][2], Q / PS[b][2])
        # trials: places along the path (one per allowed distance, 0.03 arcsec apart or more) times common offsets within the prediction error
        TR = np.array([e["track"] for e in u]); keep = [0]
        for k in range(1, TR.shape[1]):
            if np.hypot(*(TR[:, k] - TR[:, keep[-1]]).T).max() >= 0.03: keep.append(k)
        rad = 2.5 * np.hypot(np.array([e["sp"] for e in u]).max(), ALIGN); g = np.arange(-6, 7) * 0.035; ox, oy = (v.ravel() for v in np.meshgrid(g, g)); m = np.hypot(ox, oy) <= rad + 0.01; ox, oy = ox[m], oy[m]
        Pt = (TR[:, keep][:, :, None, :] + np.stack([ox, oy], -1)[None, None]).reshape(len(u), -1, 2); B = np.array([e["band"] for e in u]); fx = np.array(r["fixed"])

        def flux(e, x, y):
            F, Q = M[e["file"]]; f, s = at(F, e, x, y), at(Q, e, x, y)
            if e["level"] == 1:
                t = np.array([at(M[q["file"]][0], q, x, y) for q in r["templates"]]); v = np.array([at(M[q["file"]][1], q, x, y) for q in r["templates"]]); n = np.isfinite(t).sum(0); f = np.where(n > 0, f - np.nansum(t, 0) / np.maximum(n, 1), np.nan); s = np.sqrt(s ** 2 + np.nansum(np.where(np.isfinite(t), v ** 2, 0), 0) / np.maximum(n, 1) ** 2)
            return f, s
        # blank places: the whole path moved by one offset, as clear of fixed sources as the object's own path is, 2 arcsec or more from it
        want = [e["level"] for e in u]; own = [nearby(TR[k][keep], fx) for k in range(len(u))]; blank = []; reach = np.array([[-rad, -rad], [-rad, rad], [rad, -rad], [rad, rad]])
        for _ in range(60 * NBLANK):
            if len(blank) >= NBLANK: break
            if 1 in want and rng.uniform() < 0.8: j = rng.integers(len(fx)); k = rng.integers(len(u)); q = fx[j, :2] + rng.normal(0, 1, 2) * fx[j, 2] * 0.7 - TR[k][len(TR[k]) // 2]
            else: q = rng.uniform(-34, 34, 2)
            if np.hypot(*q) < 2 + np.hypot(*np.ptp(TR[0], 0)) or abs(q).max() > 34: continue
            lv = [level(TR[k][keep] + q, fx) for k in range(len(u))]
            if any(v > w for v, w in zip(lv, want)) or (1 in want and 1 not in lv): continue
            if any(o[1] and v and (n[0] < 0.8 * o[0] or n[1] > 1.2 * o[1]) for o, v, n in zip(own, lv, (nearby(TR[k][keep] + q, fx) for k in range(len(u))))): continue   # neighbour no worse than the object's own
            if any(not np.isfinite(flux(e, TR[k][keep][:, None, 0] + q[0] + reach[None, :, 0], TR[k][keep][:, None, 1] + q[1] + reach[None, :, 1])[0]).all() for k, e in enumerate(u)): continue   # off the detector, or a dead pixel
            blank.append(q)
        blank = np.array(blank); FB, SB = (np.array(v) for v in zip(*[flux(e, blank[:, None, 0] + Pt[k][None, :, 0], blank[:, None, 1] + Pt[k][None, :, 1]) for k, e in enumerate(u)])); c0 = Pt.shape[1] // 2
        z = FB[:, :, c0] / SB[:, :, c0]; med = np.nanmedian(z, 1); sc = 1.4826 * np.nanmedian(abs(z - med[:, None]), 1); fix = lambda F, S: ((F - (med.reshape((-1,) + (1,) * (F.ndim - 1))) * S), S * np.maximum(sc, 1).reshape((-1,) + (1,) * (F.ndim - 1)))
        Fb, Sb = fix(FB, SB); _, T = combine(Fb, Sb, B); top = T.max(1); thr = float(np.quantile(top, 1 - PFALSE))
        # invented objects at the lowest flux the search allows, on a random place of the path, added to the blank places
        n = len(blank); k = rng.integers(len(keep), size=n); er = rng.normal(0, 1, (n, 2)) * np.hypot(max(e["sp"] for e in u), ALIGN); amp = 10 ** (0.4 * SCAT * rng.normal(0, 1, n))

        def recover(level_flux):
            G = Fb.copy()
            for q, e in enumerate(u):
                true = TR[q][np.array(keep)[k]] + er; J = np.array(e["pix"])[1:3] / 60; d = (Pt[q][None] - true[:, None]) @ J; i = np.rint(d * OS).astype(int) + 3 * OS; ok = ((i >= 0) & (i <= 6 * OS)).all(-1); i = np.where(ok[..., None], i, 0); G[q] += np.where(ok, PS[e["file"][-4:]][1][i[..., 1], i[..., 0]], 0) * (level_flux * amp * B[q])[:, None]
            return float((combine(G, Sb, B)[1].max(1) > thr).mean())
        rec.update(blank=n, trials=int(Pt.shape[1]), threshold=round(thr, 2), noise_scale=np.round(sc, 2).tolist(), blank_median=np.round(med, 2).tolist(), recovered_lowest=round(recover(r["flow"]), 3), recovered_best=round(recover(r["fml"]), 3))
        if look:
            Ft, St = fix(*(np.array(v) for v in zip(*[flux(e, Pt[k][:, 0], Pt[k][:, 1]) for k, e in enumerate(u)]))); f, T = combine(Ft, St, B); j = int(T.argmax()); ratio = float(f[j] / r["fml"]); p = float((top >= T[j]).mean())
            v = "present" if T[j] > thr and FLUX[0] <= ratio <= FLUX[1] else "undecided" if T[j] > thr else "absent" if rec["recovered_lowest"] >= RECOVER else "undecided"
            rec.update(snr=round(float(T[j]), 2), flux=round(float(f[j]), 1), flux_ratio=round(ratio, 2), blank_as_high=p, exposure_snr=np.round(Ft[:, j] / St[:, j], 1).tolist(), files=[e["file"] for e in u], hits=[e["hit"] for e in u], verdict=v)
        res.append(rec); print({k: v for k, v in rec.items() if k != "files"}, flush=True)
    if look:
        g = sum(r["kind"] == "found" and r["verdict"] == "present" for r in res); print("found objects present:", g, "of", NFOUND, "->", "test valid" if g >= NFOUND - 1 else "TEST VOID: all undecided")
    json.dump(res, open(a[2], "w"), indent=1)


def simulate(a):
    """invented cut-outs: noise, a Gaussian PSF, stars; half of the objects are put in at the lowest allowed flux"""
    R = json.load(open(a[0])); rng = np.random.default_rng(5); out = Path(a[1]); out.mkdir(parents=True, exist_ok=True); yy, xx = np.mgrid[0:2 * HALF + 1, 0:2 * HALF + 1]; g = lambda x, y, X, Y: np.exp(-((X - x) ** 2 + (Y - y) ** 2) / 2 / 0.7 ** 2) / (2 * np.pi * 0.7 ** 2); put = {r["id"]: n % 2 == 0 for n, r in enumerate(R)}; print("put in:", [k for k, v in put.items() if v])
    for f, w in files(R).items():
        S = {}; k = 50.0; s = np.mean([e.get("sigma", 12) for _, e in w]) * 0.4
        for n, e in w:
            r = next(q for q in R if q["id"] == n); d = rng.normal(0, s, xx.shape) + 300; x0, y0 = corner(e)
            for fx, fy, c in r["fixed"]:
                x, y = topix(e, fx, fy) - [x0, y0]
                if -5 < x < 706 and -5 < y < 706: ys, xs = slice(max(int(y) - 8, 0), int(y) + 9), slice(max(int(x) - 8, 0), int(x) + 9); d[ys, xs] += 150 * g(x, y, xx[ys, xs], yy[ys, xs])
            if put[n] and "track" in e: x, y = topix(e, *e["track"][len(e["track"]) // 3]) - [x0, y0]; d += r["flow"] * e["band"] * g(x, y, xx, yy)
            S.update({n + "_data": (d / k).astype(np.float32), n + "_err": np.full(d.shape, s / k, np.float32), n + "_dq": np.zeros(d.shape, np.uint32)})
        st = np.c_[rng.uniform(100, 3900, (30, 2)), rng.uniform(1e3, 1e4, 30)]; Y, X = np.mgrid[-15:16, -15:16]; S["star_xyf"] = st; S["star_img"] = np.array([(q * g(x - round(x), y - round(y), X, Y) + rng.normal(300, s, X.shape)) / k for x, y, q in st], np.float32); np.savez(out / (f + ".npz"), **S)


if __name__ == "__main__":
    dict(plan=plan, fetch=fetchall, measure=measure, simulate=simulate)[sys.argv[1]](sys.argv[2:])

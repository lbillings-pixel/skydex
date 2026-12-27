"""Blind image check (docs/prereg_images.md, amendment A3).
usage: images.py plan <eight arguments of leak.py, the last being survivors.json> <F129 catalogue dir> <plan.json>
       images.py extra <rescue.json> <places.json> <F129 catalogue dir> <first plan.json> <img_key2.json> <first cutout dir> <new plan.json> <new cutout dir>   (amendment A8)
       images.py roman <loop/tools> <plan.json> <cutout dir>
       images.py panels <plan.json> <cutout dir> <out dir> <key.json> <VIDEO J stack> [...]"""
import glob, json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; HALF, STEP = 4.0, .1      # half side of a panel and pixel step, arcsec
G = np.arange(-HALF, HALF + 1e-6, STEP)
def fit(c, ra, de):
    """sky offsets (arcsec east, north of ra, de) to pixels, affine, from the 60 nearest bright sources of the image's own catalogue"""
    dx, dy = (c["ra_psf"] - ra) * np.cos(np.radians(de)) * 3600, (c["dec_psf"] - de) * 3600; k = np.where(c["psf_flux"] > 15 * c["psf_flux_err"])[0]; k = k[np.argsort(np.hypot(dx[k], dy[k]))[:60]]; F = np.c_[np.ones(len(k)), dx[k], dy[k]]; o = []
    for q in ("x_psf", "y_psf"):
        v = c[q][k]; m = np.ones(len(k), bool)
        for _ in range(3): p = np.linalg.lstsq(F[m], v[m], rcond=None)[0]; r = abs(v - F @ p); m = r < max(3 * np.median(r[m]), .05)
        o.append(p.tolist())
    return o
def plan(a):
    import pyarrow.parquet as pq
    cdir, out = a[8], a[9]; sys.argv = ["x", *a[:8]]; g = {"__file__": str(H / "leak.py"), "__name__": "x"}; exec((H / "leak.py").read_text(encoding="utf8").split("# --- a. ordinary stars of the field")[0], g)
    A, M, R = g["A"], g["M"], g["R"]; mv = g["moved"](A); rng = np.random.default_rng(1403); vid = g["P"]["vid"]; S = [r["video_row"] for r in json.load(open(a[7]))["rows"]]; real = [int(np.where(vid == v)[0][0]) for v in S]
    J = A[:, 4]; red = np.where(mv & (M["f106"] - M["f129"] >= .45) & (M["f129"] - M["f146"] > R["k1_plus_2sigma_max"]))[0]; still = np.where((np.hypot(*A[:, 8:10].T) < .08) & g["ordn"] & (A[:, 15] == 0))[0]; used = set(); it = [(i, "survivor") for i in real]
    for n, i in enumerate(rng.permutation(real)):
        pool, kind = (red, "moving control") if n % 2 else (still, "still control"); pool = np.array([x for x in pool if x not in used]); j = pool[np.argsort(abs(J[pool] - J[i]))[:8]]; j = int(rng.choice(j)); used.add(j); it.append((j, kind))
    files = sorted(glob.glob(cdir + "/r0140001*_f129.parquet")); C = {}; P = []
    def cat(f):
        if f not in C:
            t = pq.read_table(f, columns=["ra_psf", "dec_psf", "x_psf", "y_psf", "psf_flux", "psf_flux_err"]); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names}; ok = np.isfinite(sum(c.values())); C[f] = {k: v[ok] for k, v in c.items()}
        return C[f]
    boxes = {}
    for f in files: t = pq.read_table(f, columns=["ra_psf", "dec_psf"]); r, d = (t[k].to_numpy(zero_copy_only=False).astype(float) for k in ("ra_psf", "dec_psf")); boxes[f] = (np.nanmin(r), np.nanmax(r), np.nanmin(d), np.nanmax(d))
    for i, kind in it:
        ra, de = A[i, 16], A[i, 17]; o = A[i, 8:10]; cd = np.cos(np.radians(de)); best = None
        for f, b in boxes.items():
            if not (b[0] < ra < b[1] and b[2] < de < b[3]): continue
            c = cat(f); d = np.hypot((c["ra_psf"] - ra) * cd * 3600 - o[0], (c["dec_psf"] - de) * 3600 - o[1]); j = int(np.argmin(d))
            if d[j] > .3: continue
            e = min(c["x_psf"][j], c["y_psf"][j], 4087 - c["x_psf"][j], 4087 - c["y_psf"][j])
            if best is None or min(e, 80) > min(best[0], 80): best = (e, f, float(c["ra_psf"][j]), float(c["dec_psf"][j]), float(d[j]))
        if best is None: print("no image for one", kind); continue
        off = o.tolist()
        if kind == "still control": z = A[int(rng.choice(real)), 8:10]; off = z.tolist()       # A3: decoy offset of a survivor, on a random side
        P.append(dict(kind=kind, vid=int(vid[i]), J=float(J[i]), video=[float(ra), float(de)], true_offset=o.tolist(), shown_offset=off, decoy=("first" if rng.random() < .5 else "second") if kind == "still control" else None, file=Path(best[1]).stem, roman=best[2:4], match=best[4], fit=fit(cat(best[1]), best[2], best[3]), edge=float(best[0])))
    json.dump(P, open(out, "w"), indent=1); print({k: sum(p["kind"] == k for p in P) for k in ("survivor", "moving control", "still control")}, "images", len({p["file"] for p in P}), "smallest edge", round(min(p["edge"] for p in P)))
def extra(rf, plf, cdir, p1, k2, cd1, out, cd2):
    """A8: the extra sources, found in each exposure at their measured Roman place, with 6 moving and 6 still controls of the first review that the second one did not use"""
    import pyarrow.parquet as pq, shutil
    S = json.load(open(rf))["rows"]; L = json.load(open(plf)); P1 = json.load(open(p1)); used = {v["vid"] for v in json.load(open(k2)).values()}; rng = np.random.default_rng(1404); P = []; cd2 = Path(cd2); cd2.mkdir(parents=True, exist_ok=True); best = {}
    for f in sorted(glob.glob(cdir + "/r0140001*_f129.parquet")):
        t = pq.read_table(f, columns=["ra_psf", "dec_psf", "x_psf", "y_psf", "psf_flux", "psf_flux_err"]); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names}; ok = np.isfinite(sum(c.values())); c = {k: v[ok] for k, v in c.items()}
        for r in S:
            q = L[str(r["video_row"])]
            if not len(c["ra_psf"]) or not (c["ra_psf"].min() < q["ra"] < c["ra_psf"].max() and c["dec_psf"].min() < q["dec"] < c["dec_psf"].max()): continue
            d = np.hypot((c["ra_psf"] - q["ra"]) * np.cos(np.radians(q["dec"])), c["dec_psf"] - q["dec"]) * 3600; j = int(np.argmin(d)); e = min(c["x_psf"][j], c["y_psf"][j], 4087 - c["x_psf"][j], 4087 - c["y_psf"][j])
            if d[j] < .1 and (r["video_row"] not in best or min(e, 80) > min(best[r["video_row"]][0], 80)): best[r["video_row"]] = (e, Path(f).stem, float(c["ra_psf"][j]), float(c["dec_psf"][j]), float(d[j]), fit(c, c["ra_psf"][j], c["dec_psf"][j]))
    for r in S:
        e, f, ra, de, d, ft = best[r["video_row"]]; o = r["offset_arcsec"]["J"]; P.append(dict(kind="survivor", vid=r["video_row"], J=r["J_eso"], video=[r["ra_video"], r["dec_video"]], true_offset=o, shown_offset=o, decoy=None, file=f, roman=[ra, de], match=d, fit=ft, edge=float(e)))
    for kind in ("moving control", "still control"):
        pool = [n for n, p in enumerate(P1) if p["kind"] == kind and p["vid"] not in used and (Path(cd1) / f"r{n}.npy").exists()]; big = [n for n in pool if kind[0] == "m" and np.hypot(*P1[n]["true_offset"]) > .5]; rest = [n for n in pool if n not in big]
        for n in big + [int(x) for x in rng.permutation(rest)[:6 - len(big)]]: shutil.copy(Path(cd1) / f"r{n}.npy", cd2 / f"r{len(P)}.npy"); P.append(P1[n])
    json.dump(P, open(out, "w"), indent=1); print([(p["kind"], p["J"].__round__(2)) for p in P if p["kind"] != "survivor"], len(P))
def roman(tools, pf, cd):
    import asdf
    from scipy.ndimage import map_coordinates
    sys.path.insert(0, tools); import fetch
    P = json.load(open(pf)); cd = Path(cd); cd.mkdir(parents=True, exist_ok=True); need = {}
    for n, p in enumerate(P): need.setdefault(p["file"], []).append(n)
    for f, w in need.items():
        if all((cd / f"r{n}.npy").exists() for n in w): continue
        im = cd / (f + "_cal.asdf"); fetch.download("https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name=" + f + "_cal.asdf", im)
        with asdf.open(im, memmap=False, lazy_load=True) as a: d = np.array(a["roman"]["data"], np.float32)
        for n in w:
            (a0, a1, a2), (b0, b1, b2) = P[n]["fit"]; E, N = np.meshgrid(G, G); np.save(cd / f"r{n}.npy", map_coordinates(d, [b0 + b1 * E + b2 * N, a0 + a1 * E + a2 * N], order=1, cval=np.nan))
        im.unlink(); print(f, len(w), flush=True)
    print("DONE", flush=True)
def panels(pf, cd, out, key, *stacks):
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    P = json.load(open(pf)); cd, out = Path(cd), Path(out); out.mkdir(parents=True, exist_ok=True); V = {}
    for s in stacks:
        with fits.open(s) as h:
            x = next(q for q in h if q.data is not None and getattr(q.data, "ndim", 0) == 2); d = np.asarray(x.data, np.float32); w = WCS(x.header)
            for n, p in enumerate(P):
                ra, de = p["video"]; cd_ = np.cos(np.radians(de)); o = p["true_offset"]; E, N = np.meshgrid(G + o[0], G + o[1]); px, py = w.all_world2pix(ra + E.ravel() / 3600 / cd_, de + N.ravel() / 3600, 0)   # centred on the Roman place, VIDEO frame
                if px.min() < 2 or py.min() < 2 or px.max() > d.shape[1] - 3 or py.max() > d.shape[0] - 3: continue
                v = map_coordinates(d, [py, px], order=1).reshape(E.shape)
                big = d[int(py.min()):int(py.max()) + 1, int(px.min()):int(px.max()) + 1]; noise = 1.4826 * np.median(abs(big - np.median(big)))
                if noise > .3 and (n not in V or np.std(v) < np.std(V[n][0]) * .5): V[n] = (v, Path(s).name)
    order = np.random.default_rng(20261227).permutation(len(P)); K = {}
    for num, n in enumerate(order, 1):
        p = P[n]
        if n not in V: print("no VIDEO image", p["kind"]); continue
        o = np.array(p["shown_offset"]); a, b = np.zeros(2), -o     # Roman place (centre) and VIDEO place
        if p["decoy"] == "first": a, b = o, np.zeros(2)             # decoy mark on the Roman side instead
        fig, ax = plt.subplots(1, 4, figsize=(15.5, 4.2))
        for q, (im, t, mark) in enumerate(((np.load(cd / f"r{n}.npy"), "NEW", 1), (V[n][0], "OLD", 1), (np.load(cd / f"r{n}.npy"), "NEW, no marks", 0), (V[n][0], "OLD, no marks", 0))):
            m = np.nanmedian(im); s = 1.4826 * np.nanmedian(abs(im - m)); r = np.hypot(*np.meshgrid(G, G)); top = np.nanmax(im[r < 1.2]); ax[q].imshow(im, origin="lower", extent=[-HALF, HALF, -HALF, HALF], cmap="gray_r", vmin=m - 2 * s, vmax=max(m + 8 * s, m + .8 * (top - m)), interpolation="nearest")
            if mark: ax[q].add_patch(plt.Circle(a, .45, fill=False, color="red", lw=1.2)); ax[q].add_patch(plt.Circle(b, .45, fill=False, color="blue", lw=1.2, ls="--"))
            ax[q].set_title(f"item {num}: {t}", fontsize=11); ax[q].set_xticks(range(-4, 5)); ax[q].set_yticks(range(-4, 5)); ax[q].grid(alpha=.15); ax[q].tick_params(labelsize=7)
        fig.tight_layout(); fig.savefig(out / f"item_{num:02d}.png", dpi=75); plt.close(fig); K[num] = dict(n=int(n), kind=p["kind"], vid=p["vid"], offset=float(np.hypot(*p["true_offset"])), stack=V[n][1])
    json.dump(K, open(key, "w"), indent=1); print("items", len(K))
if __name__ == "__main__": {"plan": lambda a: plan(a), "extra": lambda a: extra(*a), "roman": lambda a: roman(*a), "panels": lambda a: panels(*a)}[sys.argv[1]](sys.argv[2:])

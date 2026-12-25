"""Blind image check. usage: cutouts.py plan <table.npz> <checks.json> <cat dir> <plan.json>
       cutouts.py make <loop/tools> <plan.json> <image cache> <out dir> <key.json>"""
import json
import sys
from pathlib import Path

import numpy as np

RNG = np.random.default_rng(1400)


def cat(d, f):
    import pyarrow.parquet as pq
    t = pq.read_table(Path(d) / (f + ".parquet"), columns=["ra_psf", "dec_psf", "x_psf", "y_psf", "psf_flux", "psf_flux_err", "psf_gof", "sharpness"])
    c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names}; ok = np.isfinite(sum(c[k] for k in ("ra_psf", "dec_psf", "x_psf", "y_psf"))); return {k: v[ok] for k, v in c.items()}


def pix(c, ra, de):
    """sky to pixel by an affine fit to the 60 nearest bright sources of the image's own catalogue"""
    cd = np.cos(np.radians(de)); dx, dy = (c["ra_psf"] - ra) * cd * 3600, (c["dec_psf"] - de) * 3600
    k = np.where(c["psf_flux"] > 15 * c["psf_flux_err"])[0]; k = k[np.argsort(np.hypot(dx[k], dy[k]))[:60]]; F = np.c_[np.ones(len(k)), dx[k], dy[k]]
    out = []
    for q in ("x_psf", "y_psf"):
        v = c[q][k]; m = np.ones(len(k), bool)
        for _ in range(3):
            p = np.linalg.lstsq(F[m], v[m], rcond=None)[0]; r = abs(v - F @ p); m = r < max(3 * np.median(r[m]), 0.05)
        out.append(float(p[0]))
    return out


def plan(tab, chk, cdir, out):
    Z = np.load(tab); img, ep, X = Z["img"], Z["ep"], json.load(open(tab.replace(".npz", "_exp.json"))); xp, yp = Z["x_psf"], Z["y_psf"]
    S = [r for r in json.load(open(chk)) if r["set"] == "search" and r["tier"] == "accepted"]
    must = [r for r in S if r["free"]["best"] > 60 or len(r["epochs"]) == 3 or any(v and v > 3 for v in r["loo"].values())]
    rest = [r for r in S if r not in must]; pick = must + [rest[i] for i in RNG.permutation(len(rest))[:36 - len(must)]]; P = []
    for r in pick:
        i = np.array(r["rows"]); best = None
        for a in RNG.permutation(len(i)):
            for b in RNG.permutation(len(i)):
                A, B = X[img[i[a]]], X[img[i[b]]]
                if ep[i[a]] == ep[i[b]] and 0 < B["t"] - A["t"] < 1 / 24 and min(xp[i[a]], yp[i[a]], xp[i[b]], yp[i[b]]) > 45 and max(xp[i[a]], yp[i[a]], xp[i[b]], yp[i[b]]) < 4040:
                    o = [c for c in RNG.permutation(len(i)) if ep[i[c]] != ep[i[a]] and 45 < xp[i[c]] < 4040 and 45 < yp[i[c]] < 4040]
                    if o and best is None: best = (a, b, o[0])
        if best is None: print("no pair", r["epochs"], r["n"]); continue
        P.append(dict(kind="real", id=[round(r["ra"], 5), round(r["dec"], 5)], files=[X[img[i[q]]]["file"] for q in best], xy=[[float(xp[i[q]]), float(yp[i[q]])] for q in best],
                      sn=[float(Z["psf_flux"][i[q]] / Z["psf_flux_err"][i[q]]) for q in best], flux=float(Z["psf_flux"][i[best[0]]])))
    for n, k in (("blank", 12), ("stationary", 12)):
        for p in [P[i] for i in RNG.permutation([i for i, p in enumerate(P) if p["kind"] == "real"])[:k]]:
            C = [cat(cdir, f) for f in p["files"]]; c = C[0]; near = np.hypot(c["x_psf"] - p["xy"][0][0], c["y_psf"] - p["xy"][0][1])
            for _ in range(500):
                if n == "blank":
                    u = RNG.uniform(-300, 300, 2) + p["xy"][0]
                    if np.hypot(c["x_psf"] - u[0], c["y_psf"] - u[1]).min() < 0.8 / 0.11: continue
                    j = np.argmin(np.hypot(c["x_psf"] - u[0], c["y_psf"] - u[1])); ra = c["ra_psf"][j]; de = c["dec_psf"][j]
                    # sky place of u by the inverse of the local affine map
                    J = np.array([np.array(pix(c, ra + 1 / 3600 / np.cos(np.radians(de)), de)) - pix(c, ra, de), np.array(pix(c, ra, de + 1 / 3600)) - pix(c, ra, de)]).T
                    s = np.linalg.solve(J, u - np.array(pix(c, ra, de))); ra, de = ra + s[0] / 3600 / np.cos(np.radians(de)), de + s[1] / 3600
                else:
                    q = np.where((near < 900) & (near > 20) & (abs(np.log(np.maximum(c["psf_flux"], 1e-9) / p["flux"])) < 0.3) & (c["psf_gof"] < 1.6) & (c["sharpness"] > 0) & (c["sharpness"] < 1.1))[0]
                    if not len(q): break
                    j = RNG.choice(q); ra, de = c["ra_psf"][j], c["dec_psf"][j]
                xy = [pix(z, ra, de) for z in C]
                if min(min(v) for v in xy) < 45 or max(max(v) for v in xy) > 4040: continue
                if n == "stationary" and any(np.hypot(z["x_psf"] - v[0], z["y_psf"] - v[1]).min() > 1 for z, v in zip(C, xy)): continue
                P.append(dict(kind=n, files=p["files"], xy=xy, sky=[ra, de])); break
    for p in P:   # panel 4: the sky place of panel 1 in the third image
        c = cat(cdir, p["files"][0]); j = np.argsort(np.hypot(c["x_psf"] - p["xy"][0][0], c["y_psf"] - p["xy"][0][1]))
        ra, de = p.get("sky") or (c["ra_psf"][j[0]], c["dec_psf"][j[0]]); p["xy"].append(pix(cat(cdir, p["files"][2]), ra, de))
    json.dump(P, open(out, "w")); F = {f for p in P for f in p["files"]}
    print({k: sum(p["kind"] == k for p in P) for k in ("real", "blank", "stationary")}, "images", len(F), "GB about", round(len(F) * 0.214, 1), "S/N panels 1-3 min/median", np.min([p["sn"] for p in P if "sn" in p]).round(1), np.median([p["sn"] for p in P if "sn" in p]).round(1))
    print("panel 4 outside:", sum(min(p["xy"][3]) < 20 or max(p["xy"][3]) > 4068 for p in P))


def make(tools, planf, cache, out, key):
    import asdf
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, tools)
    import fetch
    P = json.load(open(planf)); cache, out = Path(cache), Path(out); cache.mkdir(parents=True, exist_ok=True); out.mkdir(parents=True, exist_ok=True)
    need = {}
    for n, p in enumerate(P):
        for q, f in enumerate(p["files"] + [p["files"][2]]): need.setdefault(f, []).append((n, q))
    H = 18
    for f, w in need.items():
        if all((cache / f"{n}_{q}.npy").exists() for n, q in w): continue
        im = cache / (f + "_cal.asdf")
        fetch.download("https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name=" + f + "_cal.asdf", im)
        with asdf.open(im, memmap=False, lazy_load=True) as a:
            d = np.array(a["roman"]["data"], np.float32)
        for n, q in w:
            x, y = P[n]["xy"][q]; ix, iy = int(round(x)), int(round(y)); c = np.full((2 * H + 1, 2 * H + 1), np.nan, np.float32)
            for a_ in range(-H, H + 1):
                for b_ in range(-H, H + 1):
                    if 0 <= iy + a_ < d.shape[0] and 0 <= ix + b_ < d.shape[1]: c[a_ + H, b_ + H] = d[iy + a_, ix + b_]
            np.save(cache / f"{n}_{q}.npy", c)
        im.unlink(); print(f, d.shape, flush=True)
    o = np.random.default_rng(len(Path(planf).name)).permutation(len(P)); K = {}
    for num, n in enumerate(o, 1):
        fig, ax = plt.subplots(1, 4, figsize=(12, 3.3))
        for q in range(4):
            c = np.load(cache / f"{n}_{q}.npy"); m = np.nanmedian(c); s = 1.4826 * np.nanmedian(abs(c - m))
            ax[q].imshow(c, origin="lower", cmap="gray", vmin=m - 2 * s, vmax=m + 10 * s, interpolation="nearest"); ax[q].set_title(f"case {num}  panel {q + 1}", fontsize=10); ax[q].set_xticks([]); ax[q].set_yticks([])
            for a_, b_ in ((-7, -3.5), (3.5, 7)):
                ax[q].plot([H + a_, H + b_], [H, H], "r-", lw=1); ax[q].plot([H, H], [H + a_, H + b_], "r-", lw=1)
        fig.tight_layout(); fig.savefig(out / f"case_{num:02d}.png", dpi=80); plt.close(fig); K[num] = dict(kind=P[n]["kind"], id=P[n].get("id"), sn=P[n].get("sn"), n=int(n))
    json.dump(K, open(key, "w")); print("cases", len(K))


if __name__ == "__main__":
    plan(*sys.argv[2:6]) if sys.argv[1] == "plan" else make(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6])

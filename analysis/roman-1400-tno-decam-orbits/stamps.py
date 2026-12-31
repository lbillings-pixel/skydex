"""Picture of the new links: signal-to-noise maps of both seasons added along the joint orbit, and along the same path 20 arcsec further east. An illustration; no number of the page comes from it. Images masked at the object's place are not counted.
usage: stamps.py <data dir> <results dir> <out.webp> <id> [...]"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o, search
D, OUT, FIG = map(Path, sys.argv[1:4]); ids = sys.argv[4:]; Rf = o.Ref(D / "ref"); g = np.arange(-30, 31) * .2; X, Y = np.meshgrid(-g, g); J = {z["id"]: z for z in json.load(open(D / "step1.json"))["objects"]}
def stack(i, east):
    num, den, used, nights = np.zeros(X.shape), np.zeros(X.shape), 0, set(); F = json.load(open(OUT / f"{i}_final.json"))
    for y in (2024, 2025):
        P = json.load(open(D / f"plan{y}.json")); E = {(r["md5"], r["hdu"]): dict(r, file=str(D / f"red{y}" / f"{r['md5']}_{r['hdu']}.npz")) for v in P.values() for r in v}
        S = search.Season(J[i], P[i], D / f"red{y}", Rf, extra=list(E.values()), store=D / "maps" / f"{i}_{y}.npy"); c = o.path(np.array(F["p"]), S.B, S.ut, S.ob, S.R)[0][S.ui]
        for j, r in enumerate(S.Z):
            if not S.ok[j] or S.S[j] is None: continue
            p = S.to_pix(r, np.c_[(X + c[j, 0] + east).ravel(), (Y + c[j, 1]).ravel()]); a, b = np.rint(p[:, 0]).astype(int), np.rint(p[:, 1]).astype(int); m = S.S[j]; ny, nx = m.shape; k = (a >= 0) & (a < nx) & (b >= 0) & (b < ny)
            if not k.reshape(X.shape)[30, 30]: continue
            v = np.full(X.size, np.nan); v[k] = np.asarray(m[b[k], a[k]], float); v = np.clip(v, -search.CLIP, search.CLIP).reshape(X.shape); w = np.isfinite(v); seen = bool(w[30, 30]); num[w] += S.a[j] * v[w]; den[w] += S.a[j] ** 2; used += seen; nights.update([search.NIGHT(r["utc"])] if seen else [])
    return num / np.sqrt(den), used, len(nights)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, len(ids), figsize=(2.1 * len(ids), 4.6), dpi=130)
for n, i in enumerate(ids):
    for k, east in enumerate((0, 20)):
        z, used, nt = stack(i, east); ax[k, n].imshow(z, cmap="gray_r", vmin=-3, vmax=9, origin="lower", interpolation="nearest"); ax[k, n].set_xticks([]); ax[k, n].set_yticks([]); print(i, east, "exposures", used, "nights", nt, "centre %.1f" % z[28:33, 28:33].max(), "highest elsewhere %.1f" % np.nanmax(np.where(np.hypot(X, Y) > 2.5, z, np.nan)), flush=True)
        if k == 0: ax[k, n].set_title(f"{i[6:]}\n{used} images, {nt} nights", fontsize=9)
ax[0, 0].set_ylabel("along the orbit", fontsize=9); ax[1, 0].set_ylabel("path moved 20″ east", fontsize=9); fig.tight_layout(pad=.6); FIG.parent.mkdir(parents=True, exist_ok=True); fig.savefig(FIG.with_suffix(".png"))
from PIL import Image; Image.open(FIG.with_suffix(".png")).convert("RGB").save(FIG, quality=88); FIG.with_suffix(".png").unlink(); print("wrote", FIG.name, FIG.stat().st_size)

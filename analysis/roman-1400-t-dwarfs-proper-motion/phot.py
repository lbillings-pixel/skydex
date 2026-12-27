"""Five-band Roman photometry of the point sources paired with VIDEO, combined over exposures; no selection, nothing listed.
usage: phot.py point|galaxy <pairs.npz> <video dir> <phot.npz> <catalogue dir> [<catalogue dir> ...]
Per VIDEO object that has a Roman F129 point source: mean flux and error per band, number of exposures, half-differences of repeats."""
import glob, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
from motion import video, xy
B = ("f087", "f106", "f129", "f146", "f213")
def load(dirs, b):
    import pyarrow.parquet as pq
    seen, P, F, E, X, X2 = set(), [], [], [], [], []
    for d in dirs:
        for f in sorted(glob.glob(f"{d}/r0140001*_{b}.parquet")):
            n = Path(f).stem
            if n in seen: continue
            t = [c.to_numpy(zero_copy_only=False) for c in pq.read_table(f, columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "is_extended"]).columns]
            k = np.isfinite(t[0]) & np.isfinite(t[1]) & (t[3] > 0) & (t[0] > 33.75) & (t[0] < 37.25) & (t[1] > -5.7) & (t[1] < -3.9) & (t[2] > 2 * t[3])
            if not k.any(): continue
            P.append(xy(t[0][k], t[1][k])); F.append(t[2][k]); E.append(t[3][k]); X2.append(t[4][k].astype(bool)); X.append(np.full(k.sum(), len(seen))); seen.add(n)
    if not P: return [np.zeros(0)] * 5 + [0]
    return np.concatenate(P), np.concatenate(F), np.concatenate(E), np.concatenate(X), np.concatenate(X2), len(seen)
def main(kind, pz, vdir, out, *dirs):
    A = np.load(pz)["A"]; A = A[(A[:, 0] == 0) & ((A[:, 2] < .5) if kind == "point" else (A[:, 2] > .5) & (A[:, 3] < .4635) & (A[:, 4] < 24.2))]; _, ix = np.unique(A[:, 1], return_index=True); A = A[ix]; J = A[:, 8:10].copy()
    pos = xy(A[:, 16], A[:, 17]) + np.nan_to_num(J)          # Roman place in the VIDEO frame (approximate)
    out_ = {"vid": A[:, 1].astype(int), "pairs": A}; ref = None
    for b in ("f129", "f087", "f106", "f146", "f213"):
        P, F, E, X, ext, n = load(dirs, b); print(b, n, "catalogues", len(P), "rows", flush=True)
        if n == 0: continue
        t = cKDTree(P)
        if b == "f129":                                       # exact Roman place: nearest F129 point source, within 0.3 arcsec
            d, i = t.query(pos, distance_upper_bound=.3); ok = np.isfinite(d); ref = np.where(ok[:, None], P[np.where(ok, i, 0)], np.nan); ref[~ok] = 1e9
        # frame shift of each exposure against F129 from its own bright matches
        d, i = cKDTree(ref[ref[:, 0] < 1e8]).query(P, distance_upper_bound=.2); k = np.isfinite(d) & (F > 20 * E); R0 = ref[ref[:, 0] < 1e8]; sh = np.zeros((X.max() + 1, 2)); D = P[k] - R0[i[k]]; o = np.argsort(X[k], kind="stable"); xs = X[k][o]; D = D[o]; s = np.searchsorted(xs, np.arange(len(sh) + 1))
        for e in range(len(sh)):
            if s[e + 1] - s[e] >= 8: sh[e] = np.median(D[s[e]:s[e + 1]], 0)
        P = P - sh[X]; t = cKDTree(P); L = t.query_ball_point(ref, .12); N = len(ref); f, er, c, hd, cov = (np.full(N, np.nan) for _ in range(5)); c[:] = 0; psf = np.zeros(N)
        for a in range(N):
            l = L[a]
            if not l: continue
            l = np.array(l); u, j = np.unique(X[l], return_index=True); l = l[j]; w = 1 / E[l] ** 2; f[a] = (F[l] * w).sum() / w.sum(); er[a] = w.sum() ** -.5; c[a] = len(l); psf[a] = (~ext[l]).mean()
            if len(l) >= 2: hd[a] = -1.25 * np.log10(F[l[0]] / F[l[1]])
        # coverage without detection: 5 sigma-like error of the nearest sources within 20 arcsec (for limits)
        d, i = t.query(ref, k=15, distance_upper_bound=25); g = np.isfinite(d); cov = np.where(g.sum(1) >= 5, np.nanmedian(np.where(g, E[np.where(g, i, 0)], np.nan), 1), np.nan)
        for k_, v in (("f", f), ("e", er), ("n", c), ("hd", hd), ("lim", cov), ("pt", psf)): out_[b + k_] = v
        print("  matched", int((c > 0).sum()), "of", N, "median shift mas", np.round(1000 * np.median(np.abs(sh), 0), 1), flush=True)
    np.savez(out, **out_)
if __name__ == "__main__": main(*sys.argv[1:])

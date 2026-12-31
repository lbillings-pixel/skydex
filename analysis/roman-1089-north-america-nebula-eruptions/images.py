"""Blind image check (prereg.md, 'After the list is opened' 2; details in amendment A2).
usage: images.py plan <list.csv> <states.parquet> <match dir> <F213 catalogue dir> <plan.json> [refused.json: exposures whose image is refused are not used]
       images.py ukidss <loop/tools> <plan.json> <cutout dir> <data dir>
       images.py roman <loop/tools> <plan.json> <cutout dir> <refused.json>
       images.py panels <plan.json> <cutout dir> <out dir> <key.json>"""
import glob, json, re, sys, time, urllib.error, urllib.parse
from pathlib import Path
import numpy as np
HALF, STEP, SEE = 6.0, .1, .85     # half side of a panel, pixel step, UKIDSS image width (arcsec)
G = np.arange(-HALF, HALF + 1e-6, STEP); C0 = np.cos(np.radians(44.3))


def fit(c, ra, de):
    """sky offsets (arcsec east, north of ra, de) to pixels, affine, from the 60 nearest bright sources of the exposure's own catalogue"""
    dx, dy = (c.ra - ra) * np.cos(np.radians(de)) * 3600, (c.dec - de) * 3600; k = np.where((c.aper04_flux > 30 * c.aper04_flux_err) & np.isfinite(c.ra + c.dec))[0]; k = k[np.argsort(np.hypot(dx.values[k], dy.values[k]))[:60]]; F = np.c_[np.ones(len(k)), dx.values[k], dy.values[k]]; o = []
    for q in ("x_centroid", "y_centroid"):
        v = c[q].values[k]; m = np.ones(len(k), bool)
        for _ in range(3):
            p = np.linalg.lstsq(F[m], v[m], rcond=None)[0]; r = abs(v - F @ p); m = r < max(3 * np.median(r[m]), .1)
        o.append(p.tolist())
    return o


def plan(lst, states, mdir, cdir, out, rf=None):
    import pandas as pd
    E, X = pd.read_csv(lst), pd.read_parquet(states); rng = np.random.default_rng(1089); P = []; box = {}; cat = {}; used = set(); no = set(json.load(open(rf))) if rf else set()
    for f in sorted(glob.glob(cdir + "/r01*.parquet")):
        t = pd.read_parquet(f, columns=["ra", "dec"]); box[f] = (t.ra.min(), t.ra.max(), t.dec.min(), t.dec.max())
    Z = {Path(f).name: pd.read_parquet(f, columns=["zp"]).zp.iloc[0] for f in sorted(glob.glob(mdir + "/r01*.parquet"))}

    def exposure(ra, de):
        """the exposure in which the place lies farthest from an edge"""
        best = None
        for f, b in box.items():
            if b[0] < ra < b[1] and b[2] < de < b[3] and Path(f).name in Z and Path(f).stem + "_cal" not in no:
                if f not in cat:
                    cat[f] = pd.read_parquet(f, columns=["ra", "dec", "x_centroid", "y_centroid", "aper04_flux", "aper04_flux_err"])
                a, b_ = fit(cat[f], ra, de); e = min(a[0], b_[0], 4087 - a[0], 4087 - b_[0])
                if e > 70 and (best is None or e > best[0]):
                    best = (float(e), f, (a, b_))
        return best

    X["d1"], X["d2"] = (X.y - X.k1).abs(), (X.y - X.k2).abs()
    for _, r in E.iterrows():
        e = int(r.epoch) if r.kind == "appeared" else (1 if r.st1 != 0 else 2); b = exposure(r.ra, r.dec)
        if b is None:
            print("no exposure for", r.id); continue
        nr = X[X[f"k{e}"].notna() & (np.hypot((X.ra - r.ra) * C0, X.dec - r.dec) < .02)]; nr = nr.iloc[np.argmin(np.hypot((nr.ra - r.ra) * C0, nr.dec - r.dec))]; yr, fs = float(nr[f"y{e}"]), int(nr.fs)  # date of the K epoch (A4), from the nearest UKIDSS source
        P.append(dict(kind="candidate", id=r.id, ra=float(r.ra), dec=float(r.dec), epoch=e, year=yr, fs=fs, file=Path(b[1]).stem, fit=b[2], zp=float(Z[Path(b[1]).name]), edge=b[0]))
        # control: an unchanged tier A star of the same exposure area, close in magnitude to the old or the new brightness of the candidate
        old = r[f"k{e}"] if r.kind != "appeared" else np.nan; want = [v for v in (old, r.k26) if np.isfinite(v) and v < 18]; want = float(rng.choice(want)); q = X[(X[f"t{e}"] == "A") & (X[f"d{e}"] < .15) & (X.st1 == 0) & (X.st2 == 0) & (np.hypot((X.ra - r.ra) * C0, X.dec - r.dec) < .06) & ~X.index.isin(used)]
        q = q.iloc[np.argsort((q[f"k{e}"] - want).abs().values)[:8]]; j = int(rng.choice(q.index.values)); used.add(j); s = X.loc[j]; b = exposure(s.ra, s.dec)
        if b:
            P.append(dict(kind="control", id=f"C{j}", ra=float(s.ra), dec=float(s.dec), epoch=e, year=float(s[f"y{e}"]), fs=int(s.fs), file=Path(b[1]).stem, fit=b[2], zp=float(Z[Path(b[1]).name]), edge=b[0]))
    json.dump(P, open(out, "w"), indent=1); print({k: sum(p["kind"] == k for p in P) for k in ("candidate", "control")}, "Roman images", len({p["file"] for p in P}))


def ukidss(tools, pf, cd, data):
    """the K image of the epoch of the change at each place: cut-out by file name and pixel range (the archive's image search answered 404 on 2026-12-31).
    data: directory with mergelog_*.csv and multiframe_*.csv of getkdates.py; the astrometry of each image comes from the table CurrentAstrometry.
    Every request needs its own 'uniq' name: without it the archive sends its first cut-out again for every other place. It counts the detectors 1 to 4, the catalogue 2 to 5. So the date, the size and the place of each reply are checked"""
    import csv, gzip, io
    from astropy.io import fits
    from astropy.wcs import WCS
    sys.path.insert(0, tools); import fetch
    P = json.load(open(pf)); cd = Path(cd); cd.mkdir(parents=True, exist_ok=True); rd = lambda t: [{k.strip().lower(): v.strip() for k, v in r.items()} for r in csv.DictReader(io.StringIO(t))]
    G = {r["framesetid"]: r for f in glob.glob(data + "/mergelog_*.csv") for r in rd(open(f).read())}; F = {r["multiframeid"]: r["filename"].split(":")[-1] for f in glob.glob(data + "/multiframe_*.csv") for r in rd(open(f).read())}
    ids = sorted({G[str(p["fs"])][f"k_{p['epoch']}mfid"] for p in P}); A = {}
    for a in range(0, len(ids), 40):
        f = Path(data) / f"astrom_{ids[a]}_{len(ids[a:a + 40])}.csv"
        if not f.exists():
            q = f"SELECT multiframeID,extNum,crvalX,crvalY,crpixX,crpixY,cd11,cd12,cd21,cd22,pv21,pv22,pv23 FROM UKIDSSDR11PLUS.CurrentAstrometry WHERE multiframeID IN ({','.join(ids[a:a + 40])})"; b = fetch.get("http://tap.roe.ac.uk/wsa/sync?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}), timeout=180)
            if b"multiframeID" not in b[:200]:
                raise SystemExit("BAD REPLY " + b[:300].decode("utf-8", "replace"))
            f.write_bytes(b); time.sleep(1)
        A.update({(r["multiframeid"], r["extnum"]): r for r in rd(f.read_text())})
    bad = 0
    for n, p in enumerate(P):
        g = G[str(p["fs"])]; m, x = g[f"k_{p['epoch']}mfid"], g[f"k_{p['epoch']}enum"]; r = A[(m, x)]; o = cd / f"u{n}_0.fits"
        if o.exists():
            continue
        w = WCS(naxis=2); v = lambda k: float(r[k]); w.wcs.ctype = ["RA---ZPN", "DEC--ZPN"]; w.wcs.crval = [v("crvalx"), v("crvaly")]; w.wcs.crpix = [v("crpixx"), v("crpixy")]; w.wcs.cd = [[v("cd11"), v("cd12")], [v("cd21"), v("cd22")]]; w.wcs.set_pv([(2, 1, v("pv21")), (2, 2, v("pv22")), (2, 3, v("pv23"))])
        px, py = (int(round(float(q))) for q in w.all_world2pix(p["ra"], p["dec"], 1)); h = 45
        for k in "ab":
            why = "ok"
            try:
                b = fetch.get("http://wsa.roe.ac.uk/cgi-bin/getFImage.cgi?" + urllib.parse.urlencode(dict(file=F[m], mfid=m, extNo=int(x) - 1, lx=max(px - h, 1), hx=px + h, ly=max(py - h, 1), hy=py + h, rf=0, flip=1, uniq=f"1089_{m}_{x}_{px}_{py}{k}"), safe="/"), timeout=180); b = gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b
            except urllib.error.HTTPError as e:
                why = f"HTTP {e.code}"; continue
            if b[:6] != b"SIMPLE":
                why = "not a FITS file"; continue
            with fits.open(io.BytesIO(b)) as q:
                if q[-1].data is None:
                    why = "no image in the file"; continue
                H = {**dict(q[0].header), **dict(q[-1].header)}; c = WCS(q[-1].header).all_world2pix(p["ra"], p["dec"], 1); off = float(np.hypot(c[0] - (px - max(px - h, 1) + 1), c[1] - (py - max(py - h, 1) + 1)))
                if abs(2000 + (float(H["MJD-OBS"]) - 51544.5) / 365.25 - p["year"]) > .02:
                    why = f"wrong date {H['MJD-OBS']}"
                elif max(q[-1].data.shape) != 2 * h + 1:
                    why = f"wrong size {q[-1].data.shape}"
                elif off > 3:
                    why = f"wrong place, {off:.0f} pixels off"
            if why == "ok":
                break
        if why != "ok":
            bad += 1; print("NO IMAGE", n, p["kind"], p["id"], why, flush=True); continue
        o.write_bytes(b); time.sleep(1)
        if n % 20 == 0:
            print(n, p["kind"], len(b), "bytes", flush=True)
    print("DONE", len(P), "missing", bad, flush=True)


def roman(tools, pf, cd, rf):
    """Roman F213 cut-outs. A refused file is listed and skipped within the owner's limits, 3 in a row or 20 in all, counted together with the catalogues in refused.json (getcat.py); any other refusal stops it"""
    import asdf, warnings; warnings.filterwarnings("ignore")
    from scipy.ndimage import map_coordinates
    sys.path.insert(0, tools); import fetch
    P = json.load(open(pf)); cd = Path(cd); cd.mkdir(parents=True, exist_ok=True); need = {}; rf = Path(rf); refused = json.loads(rf.read_text()) if rf.exists() else []; row = 0
    for n, p in enumerate(P):
        need.setdefault(p["file"], []).append(n)
    for f, w in need.items():
        if all((cd / f"r{n}.npy").exists() for n in w):
            continue
        im = cd / (f + "_cal.asdf"); name = f + "_cal"
        if name in refused:
            continue
        try:
            fetch.download("https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name=" + f + "_cal.asdf", im); row = 0
        except fetch.HostBlocked as e:
            ev = json.loads(fetch.FLAG_LOG.read_text(encoding="utf-8").splitlines()[-1]); im.with_name(im.name + ".part").unlink(missing_ok=True)
            if not (ev.get("event") == "403" and ev.get("host") == "mast.stsci.edu" and name in ev.get("url", "") and ev.get("code") == "AccessDenied" and "s3" in (ev.get("refused_by") or "")):
                print("STOPPED BY HOST BLOCK", f, repr(e)[:200], flush=True); raise SystemExit(3)
            refused.append(name); row += 1; rf.write_text(json.dumps(refused)); print("REFUSED", name, "in a row", row, "in all", len(refused), flush=True)
            if row >= 3 or len(refused) >= 20:
                print("STOPPED: refusal limit", flush=True); raise SystemExit(3)
            (fetch.FLAGS / "blocked_mast.stsci.edu").unlink(); fetch._log_flag({"host": "mast.stsci.edu", "event": "403 flag removed: one refused file skipped, within the owner's limits", "file": name}); time.sleep(30); continue
        size = im.stat().st_size
        with asdf.open(im, memmap=False, lazy_load=True) as a:
            d = np.array(a["roman"]["data"], np.float32); mj = float(a["roman"]["meta"]["photometry"]["conversion_megajanskys"])
        for n in w:
            (a0, a1, a2), (b0, b1, b2) = P[n]["fit"]; E, N = np.meshgrid(G, G); np.save(cd / f"r{n}.npy", map_coordinates(d, [b0 + b1 * E + b2 * N, a0 + a1 * E + a2 * N], order=1, cval=np.nan))
            P[n]["kflux_per_unit"] = mj * 1e6 * 1e9 / (3600 * 180 / np.pi) ** 2 * 10 ** (-.4 * (31.4 - P[n]["zp"]))  # MJy/sr -> nJy per square arcsec -> K flux (K = 0 star) per square arcsec
        json.dump(P, open(pf, "w"), indent=1); im.unlink(); print(f, len(w), round(size / 1e6), "MB", flush=True)
    print("DONE", sum((cd / f"r{n}.npy").exists() for n in range(len(P))), "of", len(P), flush=True)


def panels(pf, cd, out, key):
    """one figure per item: OLD (UKIDSS K of the epoch of the change), NEW blurred to the same sharpness, NEW as taken; one brightness scale for all three, set by the zero points.
    Roman pixels without a value (the core of a star too bright for the detector) are drawn in blue; for the blurred image they take the largest value within 0.5 arcsec, so the star shown is at least that bright (amendment A10)"""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    P = json.load(open(pf)); cd, out = Path(cd), Path(out); out.mkdir(parents=True, exist_ok=True); K = {}; order = np.random.default_rng(20261231).permutation(len(P)); E, N = np.meshgrid(G, G); R = np.hypot(E, N)
    for num, n in enumerate(order, 1):
        p = P[n]
        if not (cd / f"r{n}.npy").exists() or "kflux_per_unit" not in p:
            print("no Roman image for item", n, p["kind"], p["id"]); continue
        new = np.load(cd / f"r{n}.npy") * p["kflux_per_unit"]; old = None
        for f in sorted(cd.glob(f"u{n}_*.fits")):
            with fits.open(f) as h:
                x = next(q for q in h if q.data is not None and getattr(q.data, "ndim", 0) == 2); H = {**{k: v for k, v in h[0].header.items()}, **{k: v for k, v in x.header.items()}}; year = 2000 + (float(H["MJD-OBS"]) - 51544.5) / 365.25
                if abs(year - p["year"]) > .02:  # A4: the image of that very epoch, by its date
                    continue
                d = np.asarray(x.data, np.float64); w = WCS(x.header); px, py = w.all_world2pix(p["ra"] + E.ravel() / 3600 / np.cos(np.radians(p["dec"])), p["dec"] + N.ravel() / 3600, 0); v = map_coordinates(d, [py, px], order=1, cval=np.nan).reshape(E.shape)
                pix = abs(np.linalg.det(w.pixel_scale_matrix)) * 3600 ** 2; zp = float(H["MAGZPT"]) + 2.5 * np.log10(float(H["EXP_TIME"])) - float(H.get("EXTINCT", 0)) * ((float(H.get("AMSTART", 1)) + float(H.get("AMEND", 1))) / 2 - 1); v = v / pix * 10 ** (-.4 * zp)
                if old is None or np.isfinite(v).sum() > np.isfinite(old).sum():
                    old = v
        if old is None:
            print("no UKIDSS image of", round(p["year"], 2), "for item", n, p["kind"]); continue
        hole = ~np.isfinite(new); full = np.where(hole, maximum_filter(np.where(hole, -np.inf, new), size=int(1 / STEP) + 1), new); full[~np.isfinite(full)] = np.nanmedian(new); soft = gaussian_filter(full, np.sqrt(SEE ** 2 - .1 ** 2) / 2.355 / STEP); a, b = old - np.nanmedian(old), soft - np.nanmedian(soft)
        s = 1.4826 * np.nanmedian(abs(a - np.nanmedian(a))); top = max(np.nanpercentile(a[R < 5], 99.3), np.nanpercentile(b[R < 5], 99.3), 8 * s); fig, ax = plt.subplots(1, 3, figsize=(13, 4.5))
        for q, (im, t, v1) in enumerate(((a, "OLD", top), (b, "NEW, same sharpness", top), (new - np.nanmedian(new), "NEW, as taken", top * 6))):
            ax[q].imshow(np.arcsinh(im / v1 * 5), origin="lower", extent=[-HALF, HALF, -HALF, HALF], cmap="gray_r", vmin=np.arcsinh(-2 * s / v1 * 5), vmax=np.arcsinh(5))
            if q and hole.any():
                ax[q].imshow(np.where(hole, 1., np.nan), origin="lower", extent=[-HALF, HALF, -HALF, HALF], cmap="winter", vmin=1, vmax=2, alpha=1 if q == 2 else .35)
            ax[q].add_patch(plt.Circle((0, 0), 1.0, fill=False, color="red", lw=1)); ax[q].set_title(f"item {num}: {t}", fontsize=11); ax[q].tick_params(labelsize=7)
        fig.tight_layout(); fig.savefig(out / f"item_{num:03d}.png", dpi=75); plt.close(fig); z = R < 1.0; K[num] = dict(n=int(n), kind=p["kind"], id=p["id"], missing_core=int((hole & z).sum()), dmag_image=float(-2.5 * np.log10(max(b[z].sum(), 1e-12) / max(a[z].sum(), 1e-12))))
    json.dump(K, open(key, "w"), indent=1); print("items", len(K))


if __name__ == "__main__":
    {"plan": plan, "ukidss": ukidss, "roman": roman, "panels": panels}[sys.argv[1]](*sys.argv[2:])

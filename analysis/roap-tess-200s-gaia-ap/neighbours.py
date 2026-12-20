"""Gaia DR3 sources near each class A star, and the pulsation offset on the sky.
usage: neighbours.py <loop/tools> <cut_dir> <pixels.json> <out.json> <stars.json>
For each neighbour within 63 arcsec: the fractional amplitude it would need to make the signal alone, and its distance from the mean signal position in units of the measured scatter."""
import csv, io, json, sys, urllib.parse
import warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch  # noqa: E402
import pixels  # noqa: E402
warnings.filterwarnings("ignore"); P = json.load(open(sys.argv[3])); out = {}; pixels.load_stars(sys.argv[5])
for t, (ra, de, fs, S) in pixels.STARS.items():
    q = f"SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{63 / 3600}))"
    c = Path(sys.argv[4]).parent / f"gaia_{t}.csv"
    if not c.exists():
        c.write_bytes(fetch.get("https://gea.esac.esa.int/tap-server/tap/sync?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)), timeout=120))
    G = [{k: (float(v) if v and k != "source_id" else v) for k, v in r.items()} for r in csv.DictReader(io.StringIO(c.read_text()))]
    co = np.cos(np.radians(de)); xy = lambda g: ((g["ra"] - ra) * 3600 * co, (g["dec"] - de) * 3600)
    me = min((g for g in G if g["phot_g_mean_mag"]), key=lambda g: np.hypot(*xy(g)) + 3 * g["phot_g_mean_mag"]); res = dict(target=me["source_id"], G=me["phot_g_mean_mag"], bp_rp=me["bp_rp"], plx=me["parallax"], ruwe=me["ruwe"], freqs=[])
    for n, f in enumerate(fs):
        pts, wt, rows = [], [], []
        for r in P[str(t)]["sectors"]:
            if "freqs" not in r:
                continue
            v = r["freqs"][n]
            with fits.open(Path(sys.argv[2]) / f"{t}_s{r['sector']:04d}.fits") as h:
                w = WCS(h[2].header)
            x0, y0 = map(float, w.all_world2pix(ra, de, 0)); d = np.array(v["offset_px"]) - v["planted_median_px"]; a, b = w.all_pix2world(x0 + d[0], y0 + d[1], 0)
            e = 21 * float(np.hypot(*v["planted_scatter_px"])) / 2 ** .5; pts.append([(a - ra) * 3600 * co, (b - de) * 3600]); wt.append(1 / e ** 2); rows.append((r["sector"], [round(float(z), 1) for z in pts[-1]], round(e, 1), v["amp_ppm"]))
        pts, wt = np.array(pts), np.array(wt); mean = (pts * wt[:, None]).sum(0) / wt.sum(); err = float(wt.sum() ** -.5); amp = float(np.mean([r[3] for r in rows]))
        nb = []
        for g in G:
            if g is me or not g["phot_g_mean_mag"]:
                continue
            p = np.array(xy(g)); dm = g["phot_g_mean_mag"] - me["phot_g_mean_mag"]
            nb.append(dict(id=g["source_id"], east_north=[round(float(z), 1) for z in p], dG=round(dm, 2), bp_rp=g["bp_rp"], needed_fraction=round(amp * 1e-6 * 10 ** (0.4 * dm), 4), sigma=round(float(np.hypot(*(p - mean)) / err), 1)))
        nb.sort(key=lambda b: b["sigma"]); res["freqs"].append(dict(f=f, per_sector=rows, mean_offset_arcsec=[round(float(z), 1) for z in mean], err_arcsec=round(err, 1), target_sigma=round(float(np.hypot(*mean) / err), 1), neighbours=nb))
        print(t, "G %.2f" % me["phot_g_mean_mag"], "f", f, "offset E,N", res["freqs"][-1]["mean_offset_arcsec"], "+-", round(err, 1), "target", res["freqs"][-1]["target_sigma"], "sigma; sectors", rows)
        for b in [b for b in nb if b["needed_fraction"] < 0.5][:6]:
            print("     ", b)
    out[str(t)] = res
json.dump(out, open(sys.argv[4], "w"), indent=0)

"""Euclid DR1 MER tiles near a position, and for each tile the per-stack FINAL-CAT files with their epochs
(from the product XMLs: Purpose, ObservationIdList, First/Last/Reference observation MJD, data file name).
Usage: python -I eu_tiles.py <euclid_tiles_dr1.csv> <ra> <dec> <radius_deg> <out.csv>"""
import sys, re, struct, urllib.request, numpy as np, pandas as pd

B = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com/"
tf, ra0, de0, rad, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]

def poly(h):
    b = bytes.fromhex(h); o = '<' if b[0] == 1 else '>'
    t = struct.unpack(o + 'I', b[1:5])[0]; i = 5 + (4 if t & 0x20000000 else 0) + 4
    n = struct.unpack(o + 'I', b[i:i + 4])[0]; i += 4
    return np.frombuffer(b[i:i + 16 * n], dtype=o + 'f8').reshape(n, 2)

T = pd.read_csv(tf); T["tile"] = T.observationid.str.split("_").str[0]
T["ra"], T["dec"] = zip(*[poly(h)[:-1].mean(0) for h in T.poly])
T = T.drop_duplicates("tile")
d = np.hypot(((T.ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(de0)), T.dec - de0)
tiles = T[d < rad].assign(dist=d[d < rad]).sort_values("dist")
print(tiles[["tile", "ra", "dec", "dist"]].to_string())

def get(u):
    return urllib.request.urlopen(u, timeout=120).read().decode("utf-8", "replace")

rows = []
for tile in tiles.tile:
    lst = get(f"{B}?list-type=2&prefix=dr1/catalogs/MER_FINAL_CATALOG/{tile}/")
    sizes = dict(re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", lst))
    for k in [k for k in sizes if k.endswith("compressed_catalog-0.xml")]:
        x = get(B + k)
        g = lambda tag: (re.search(rf"<{tag}>([^<]*)</{tag}>", x) or [None, None])[1]
        mjds = [float(v) for v in re.findall(r"<MJD>([^<]+)</MJD>", x)]
        files = [f for f in re.findall(r"<FileName>([^<]+)</FileName>", x) if "FINAL-CAT_" in f]
        for f in files:
            key = f"dr1/catalogs/MER_FINAL_CATALOG/{tile}/{f}"
            rows.append(dict(tile=tile, purpose=g("Purpose"), obs=g("ObservationIdList"), mjd_first=min(mjds) if mjds else None,
                             mjd_last=max(mjds) if mjds else None, mjd_list=" ".join(f"{m:.4f}" for m in mjds),
                             file=f, MB=round(int(sizes.get(key, 0)) / 1e6, 1), xml=k.split("/")[-1]))
R = pd.DataFrame(rows).sort_values(["tile", "mjd_first"])
R.to_csv(out, index=False)
print(R[["tile", "purpose", "obs", "mjd_first", "mjd_last", "MB"]].to_string())

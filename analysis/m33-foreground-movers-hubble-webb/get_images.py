"""Byte-range cut-outs of the PHATTER drizzled mosaics (2017-18) around the stars of the first count, and the list of earlier Webb level 3 mosaics (2022-24) that contain them.
usage: get_images.py <tools dir> <first_count.json> <out dir> hubble|webb"""
import json
import sys
import urllib.parse
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore"); sys.path.insert(0, sys.argv[1]); sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch
from get_head import get, head

C = json.load(open(sys.argv[2])); O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); HALF = 3.0  # arcsec


def cut(u, h, off, ra, de, f):
    """Square cut-out of +-HALF arcsec saved with the pixel place of the centre."""
    if f.exists(): return
    w = WCS(h, naxis=2); sc = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600); by = abs(h["BITPIX"]) // 8; dt = {-32: ">f4", -64: ">f8"}[h["BITPIX"]]; nx = h["NAXIS1"]; x, y = (float(v) for v in w.all_world2pix(ra, de, 0)); k = int(HALF / sc); y0, x0 = round(y) - k, round(x) - k; n = 2 * k + 1; a = off + (y0 * nx + x0) * by; e = off + ((y0 + n - 1) * nx + x0 + n) * by
    if e - a < 4e7: d = np.frombuffer(get(u, a, e), dt); s = np.stack([d[j * nx: j * nx + n] for j in range(n)])
    else: s = np.stack([np.frombuffer(get(u, off + ((y0 + j) * nx + x0) * by, off + ((y0 + j) * nx + x0 + n) * by), dt) for j in range(n)])
    np.savez(f, im=s.astype("f4"), x=x - x0, y=y - y0, scale=sc, cd=w.pixel_scale_matrix * 3600)


if sys.argv[4] == "hubble":
    U = "https://archive.stsci.edu/hlsps/phatter/"
    for b, n in (("F475W", "acs-wfc_m33_f475w"), ("F814W", "acs-wfc_m33_f814w"), ("F160W", "wfc3-ir_m33_f160w")):
        u = U + f"hlsp_phatter_hst_{n}_v1_drz.fits"; h, off = head(u); print(b, h["NAXIS1"], h["NAXIS2"], h["BITPIX"], flush=True)
        for c in C: cut(u, h, off, c["ra"], c["dec"], O / f"{c['row']}_{b}.npz")
else:
    S3 = "https://stpubdata.s3.amazonaws.com/"; out = {}
    def ls(prefix):
        o, tok = [], None
        while True:
            q = {"list-type": "2", "prefix": prefix}
            if tok: q["continuation-token"] = tok
            x = ET.fromstring(fetch.get(S3 + "?" + urllib.parse.urlencode(q), timeout=60)); ns = {"a": x.tag.split("}")[0][1:]}; o += [(c.find("a:Key", ns).text, int(c.find("a:Size", ns).text)) for c in x.findall("a:Contents", ns)]; t = x.find("a:NextContinuationToken", ns)
            if t is None: return o
            tok = t.text
    for p in ("02128", "02130", "03322", "03436", "06555", "03383", "09512"):
        L = [k for k, s in ls(f"jwst/public/jw{p}/L3/t/") if k.endswith("i2d.fits") and "nircam" in k or k.endswith("i2d.fits") and "niriss" in k or k.endswith("i2d.fits") and "miri" in k]; print("==", p, len(L), "mosaics", flush=True)
        for k in L:
            b = get(S3 + k, 0, 115200); E = [i for i in range(0, len(b), 80) if b[i:i + 8] == b"END     "][:2]; h0 = fits.Header.fromstring(b[:E[0] + 80].decode("latin1")); a = (E[0] // 2880 + 1) * 2880; h = fits.Header.fromstring(b[a:E[1] + 80].decode("latin1")); w = WCS(h, naxis=2); hit = []
            for c in C:
                x, y = w.all_world2pix(c["ra"], c["dec"], 0)
                if 5 < x < h["NAXIS1"] - 5 and 5 < y < h["NAXIS2"] - 5: hit.append([c["row"], float(x), float(y)])
            if hit: out[k] = dict(off=(E[1] // 2880 + 1) * 2880, hdr=b[a:E[1] + 80].decode("latin1"), mjd=h0["EXPSTART"], date=h0["DATE-BEG"][:10], filt=h0["FILTER"], pupil=h0.get("PUPIL"), hit=hit); print("  ", k.split("/")[-1], h0["DATE-BEG"][:10], h0["FILTER"], h0.get("PUPIL"), "outline contains:", [q[0] for q in hit], flush=True)
    json.dump(out, open(O / "old_webb.json", "w"))

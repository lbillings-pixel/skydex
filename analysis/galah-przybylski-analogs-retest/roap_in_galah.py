"""Which Ghazaryan+2019 roAp stars (J/MNRAS/487/5922) are in GALAH DR4? Positions from Renson III/260 by HD number.
Usage: python -I roap_in_galah.py <ghazaryan_all.tsv> <renson_III260.tsv> <allspec.fits>"""
import sys
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits

roap = []
for ln in open(sys.argv[1], encoding="utf-8", errors="replace"):
    p = ln.rstrip("\n").split("\t")
    if ln.startswith("#") or len(p) < 4 or p[2].strip() != "roAp":
        continue
    roap.append(p[1].strip())
ren = {}
lines = [l.rstrip("\n") for l in open(sys.argv[2], encoding="utf-8", errors="replace") if not l.startswith("#") and l.strip()]
hdr = lines[0].split("\t")
for l in lines[3:]:
    p = dict(zip(hdr, l.split("\t")))
    if p.get("HD", "").strip():
        ren[int(p["HD"])] = (p["RAJ2000"].strip(), p["DEJ2000"].strip(), p["SpType"].strip(), p["Vmag"].strip())
with fits.open(sys.argv[3], memmap=True) as h:
    d = h[1].data
    g = SkyCoord(np.asarray(d["ra"]) * u.deg, np.asarray(d["dec"]) * u.deg)
    sid = np.asarray(d["sobject_id"]); teff = np.asarray(d["teff"]); snr = np.asarray(d["snr_px_ccd2"])
found, nopos = [], []
for name in roap:
    if not name.startswith("HD "):
        nopos.append(name); continue
    hd = int("".join(ch for ch in name[3:] if ch.isdigit()))
    if hd not in ren:
        nopos.append(name); continue
    c = SkyCoord(ren[hd][0], ren[hd][1], unit=(u.hourangle, u.deg))
    sep = c.separation(g).arcsec
    m = np.where(sep < 5)[0]
    print(f"{name:12s} V={ren[hd][3]:>5s} {ren[hd][2]:14s} GALAH rows within 5\": {len(m)}"
          + (f"  sobject {sid[m[0]]} teff {teff[m[0]]:.0f} snr2 {snr[m[0]]:.0f}" if len(m) else ""))
    if len(m):
        found.append(name)
print("roAp stars:", len(roap), "in GALAH:", len(found), found, "| no Renson position:", nopos)

"""Spectroscopic known-object check that does not depend on CDS: DESI DR1 (NOIRLab Data Lab TAP, desi_dr1.zpix, fiber
positions) and SDSS DR18 (SkyServer, specObj) in a box around the field; match the 12 candidates (eu_blue.py output)
within 2" (DESI fibers sit at the target's catalogue position, ~2016-2018, so 2" allows for 0.4" of motion).
Coordinates only are sent. Usage: python -I eu_spec.py <blue_movers.csv> <cache_dir>"""
import sys, os, io, urllib.parse, urllib.request, numpy as np, pandas as pd
B = pd.read_csv(sys.argv[1]); cache = sys.argv[2]; os.makedirs(cache, exist_ok=True)
box = (B.ra.min() - 0.3, B.ra.max() + 0.3, B.dec.min() - 0.15, B.dec.max() + 0.15)
fd = os.path.join(cache, "desi_dr1_box.csv")
if not os.path.exists(fd):
    q = (f"SELECT targetid, mean_fiber_ra, mean_fiber_dec, z, zwarn, spectype, survey, program FROM desi_dr1.zpix "
         f"WHERE mean_fiber_ra BETWEEN {box[0]} AND {box[1]} AND mean_fiber_dec BETWEEN {box[2]} AND {box[3]}")
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "1000000", "QUERY": q}).encode()
    open(fd, "wb").write(urllib.request.urlopen("https://datalab.noirlab.edu/tap/sync", d, timeout=900).read())
fs = os.path.join(cache, "sdss_dr18_box.csv")
if not os.path.exists(fs):
    q = f"SELECT ra, dec, class, z FROM specObj WHERE ra BETWEEN {box[0]} AND {box[1]} AND dec BETWEEN {box[2]} AND {box[3]}"
    u = "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch?" + urllib.parse.urlencode({"cmd": q, "format": "csv"})
    t = urllib.request.urlopen(u, timeout=300).read().decode(); open(fs, "w").write(t.split("\n", 1)[1] if t.startswith("#Table") else t)
D = pd.read_csv(fd); S = pd.read_csv(fs)
print(f"box RA {box[0]:.2f}-{box[1]:.2f}, Dec {box[2]:.2f}-{box[3]:.2f}: DESI DR1 spectra {len(D)} "
      f"({', '.join(f'{k} {v}' for k, v in D.spectype.value_counts().items())}); SDSS DR18 spectra {len(S)}")
def near(T, ra, dec, rac, decc):
    return np.hypot((T[rac] - ra) * np.cos(np.radians(dec)), T[decc] - dec) * 3600
nm = 0
for r in B.itertuples():
    dd = near(D, r.ra, r.dec, "mean_fiber_ra", "mean_fiber_dec") if len(D) else pd.Series(dtype=float)
    ds = near(S, r.ra, r.dec, "ra", "dec") if len(S) else pd.Series(dtype=float)
    hit = D[dd < 2].assign(sep=dd[dd < 2]); hs = S[ds < 2]; nm += len(hit) + len(hs)
    print(f"{r.ra:.6f} {r.dec:+.6f} VIS {r.mvis:.2f}: DESI {len(hit)}" + ("" if not len(hit) else " -> " + "; ".join(f"{h.spectype} z={h.z:.4f} zwarn={h.zwarn} sep={h.sep:.2f}\"" for h in hit.itertuples())) + f"; SDSS {len(hs)}")
print(f"total spectra within 2\" of the 12 candidates: {nm}")

"""Phase A: detector footprints of program 1085 and where Vega falls.

Reads s_region and exposure metadata from the YAML header of every *_wcs.asdf (HTTP range read, no pixels).
Writes outputs/phaseA/footprints.csv (one row per exposure x detector) and prints a summary: exposures per filter,
the detector holding Vega in each exposure, and the separation range from Vega each detector covers.

Vega: Gaia DR3 has no astrometry for Vega (too bright). Position and proper motion are from the Hipparcos new
reduction (van Leeuwen 2007) as given by SIMBAD (queried 2026-12-12 on the simbad.cfa.harvard.edu TAP mirror):
ICRS epoch J2000 279.234734787, +38.783688956; pmRA* 200.94, pmDec 286.23 mas/yr; plx 130.23 mas. They are
propagated linearly to the epoch of the observations (2026.93).

Usage: uv run --no-sync python tools/footprints.py <keys_1085_L2.tsv.gz> outputs/phaseA/footprints.csv
"""
import csv
import gzip
import math
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import romankit.s3 as s3

VEGA_RA0, VEGA_DEC0, EP0 = 279.234734787, 38.783688956, 2000.0  # Hipparcos (van Leeuwen 2007) via SIMBAD, ICRS
PMRA, PMDEC = 200.94, 286.23  # mas/yr (pmRA includes cos dec)
EPOCH = 2026.93


def vega_at(ep):
    dt = ep - EP0
    dec = VEGA_DEC0 + PMDEC * dt / 3.6e6
    ra = VEGA_RA0 + PMRA * dt / 3.6e6 / math.cos(math.radians(VEGA_DEC0))
    return ra, dec


def tangent(ra, dec, ra0, dec0):
    """Gnomonic projection, degrees."""
    a, d, a0, d0 = map(math.radians, (ra, dec, ra0, dec0))
    c = math.sin(d0) * math.sin(d) + math.cos(d0) * math.cos(d) * math.cos(a - a0)
    x = math.cos(d) * math.sin(a - a0) / c
    y = (math.cos(d0) * math.sin(d) - math.sin(d0) * math.cos(d) * math.cos(a - a0)) / c
    return math.degrees(x), math.degrees(y)


def inside(pt, poly):
    x, y = pt
    n, ins = len(poly), False
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            ins = not ins
    return ins


def seg_dist(p, a, b):
    (px, py), (ax, ay), (bx, by) = p, a, b
    dx, dy = bx - ax, by - ay
    t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / (dx * dx + dy * dy)))
    return math.hypot(px - ax - t * dx, py - ay - t * dy)


RX = {
    "s_region": re.compile(r"s_region: POLYGON ICRS\s+([-\d.\s]+?),", re.S),
    "start": re.compile(r"exposure:.*?start_time: !time/time-1\.4\.0 (\S+)", re.S),
    "exptime": re.compile(r"\n\s+exposure_time: ([\d.]+)"),
    "filter": re.compile(r"optical_element: (\w+)"),
}


def fetch(key):
    t = s3.asdf_header_text(key, 60000)
    out = {}
    for k, rx in RX.items():
        m = rx.search(t)
        out[k] = m.group(1) if m else ""
    return key, out


def main():
    keys_tsv, out = sys.argv[1], sys.argv[2]
    keys = [l.split("\t")[0] for l in gzip.open(keys_tsv, "rt") if l.split("\t")[0].endswith("_wcs.asdf")]
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(fetch, keys))
    vra, vdec = vega_at(EPOCH)
    rows = []
    for key, h in res:
        name = key.rsplit("/", 1)[1]
        m = re.match(r"(r\d{19})_(\d{4})_(wfi\d{2})_(\w+?)_wcs\.asdf", name)
        v = [float(x) for x in h["s_region"].split()]
        poly = [tangent(v[i], v[i + 1], vra, vdec) for i in range(0, len(v), 2)]
        has = inside((0.0, 0.0), poly)
        dmin = 0.0 if has else min(seg_dist((0, 0), poly[i], poly[(i + 1) % len(poly)]) for i in range(len(poly)))
        dmax = max(math.hypot(x, y) for x, y in poly)
        rows.append(dict(visit=m.group(1), exp=m.group(2), det=m.group(3), filt=m.group(4), start=h["start"],
                         exptime=h["exptime"], vega_on_det=int(has), sep_min_deg=round(dmin, 5),
                         sep_max_deg=round(dmax, 5), s_region=h["s_region"].strip()))
    rows.sort(key=lambda r: (r["start"], r["det"]))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"Vega at epoch {EPOCH}: {vra:.6f} {vdec:.6f}")
    print("files:", len(rows))
    from collections import Counter
    print("exposures per filter:", Counter(r["filt"] for r in rows if r["det"] == "wfi01"))
    print("detector holding Vega:", Counter(r["det"] for r in rows if r["vega_on_det"]))
    print("exposures with Vega on no detector:",
          sum(1 for v in {r["visit"] for r in rows} if not any(r["vega_on_det"] for r in rows if r["visit"] == v)))
    print("max separation covered (deg):", max(r["sep_max_deg"] for r in rows))


if __name__ == "__main__":
    main()

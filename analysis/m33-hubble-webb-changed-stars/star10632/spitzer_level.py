"""Star 10632 in December 2026 against its faintest Spitzer visit, without any conversion to K (added after the first final review; exploratory).
Raw: F360M against 3.6 micron and F430M against 4.5 micron, Vega zero points 280.9 and 179.7 Jy. Allowing for the field: bright sources of the catalogue of Khan et al. 2015 in the Webb mosaic, blurred to Spitzer's resolution (spitzer_field.csv), differ between the telescopes by a median offset, which is taken out.
A11: the same offset from sources near the star (the star itself, within 1.5 arcsec, left out), the share of neighbours in the star's own Spitzer flux, and the offset of sources like it: within 120 arcsec, 0.5-2 times its Spitzer flux, at most 1.5 times its neighbours' light.
usage: spitzer_level.py <spitzer.csv> <fluxes.csv> <spitzer_field.csv> <out.json> <ra> <dec>"""
import csv, json, math, sys
from statistics import median
S = list(csv.DictReader(open(sys.argv[1]))); F = {r["band"]: float(r["flux_uJy"]) for r in csv.DictReader(open(sys.argv[2])) if r["epoch"] == "Dec 2026"}; B = list(csv.DictReader(open(sys.argv[3]))); out = {}; RA, DE = map(float, sys.argv[5:7]); sep = lambda r: 3600 * math.hypot((float(r["ra"]) - RA) * math.cos(math.radians(DE)), float(r["dec"]) - DE); diff = lambda r: 2.5 * math.log10(float(r["spitzer_mJy"]) / max(float(r["webb_mJy"]), 1e-4))
def level(v, raw): o = median(v); return dict(sources=len(v), offset=round(o, 6), scatter=round(1.4826 * median(abs(q - o) for q in v), 6), leaves=round(raw - o, 6))
for ch, b, z in (("3.6", "F360M", 280.9), ("4.5", "F430M", 179.7)):
    m = [float(r["mag"]) for r in S if r["micron"] == ch]; faint = z * 1e6 * 10 ** (-.4 * max(m)); g = [2.5 * math.log10(float(r["spitzer_mJy"]) / max(float(r["webb_mJy"]), 1e-4)) for r in B if r["micron"] == ch]; o = median(g)
    raw = 2.5 * math.log10(faint / F[b]); out[ch] = dict(visits=len(m), first=min(float(r["mjd"]) for r in S), last=max(float(r["mjd"]) for r in S), faintest=max(m), faintest_uJy=round(faint), dec2026_uJy=F[b], fainter_raw=round(raw, 6), field_stars=len(g), field_offset=round(o, 6), field_scatter=round(1.4826 * median(abs(q - o) for q in g), 6), fainter_after_offset=round(raw - o, 6))
    R = [r for r in B if r["micron"] == ch]; me, = [r for r in R if sep(r) < 1.5]; s, nb = float(me["spitzer_mJy"]), float(me["neighbours_mJy"]); far = lambda r, d: 1.5 <= sep(r) < d
    out[ch]["near"] = {str(d): level([diff(r) for r in R if far(r, d)], raw) for d in (30, 60, 120)}; out[ch]["neighbours_share"] = round(nb / s, 6); out[ch]["like_the_star"] = level([diff(r) for r in R if far(r, 120) and .5 * s < float(r["spitzer_mJy"]) < 2 * s and float(r["neighbours_mJy"]) <= 1.5 * nb], raw)
json.dump(out, open(sys.argv[4], "w"), indent=1); print(json.dumps(out, indent=1))

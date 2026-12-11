"""Synthetic Roman WFI AB colours of the SpeX prism spectral standards M0-T9 (SPLAT library: STANDARDS_DWARF_SPEX-PRISM.csv)
through the SPLAT Roman-WFI filter curves, plus absolute F129 from the Dupuy & Liu (2012) MKO J relation (SPLAT
coefficients, M6-T9, fit rms 0.39 mag) and the synthetic F129 - MKO J colour.

Photon-counting AB: f_nu = int F_lam T lam dlam / int T c/lam dlam.  Colours only depend on spectral shape; the absolute
scale comes from the M_J relation.

Usage: python -I pf_templates.py pf/dl_splat pf/templates.csv
"""
import gzip, os, sys
import numpy as np
from astropy.io import fits

d, out = sys.argv[1], sys.argv[2]
STD = """11335_10505 M0;11364_10806 M1;11181_10187 M2;10823_11422 M3;12004_10444 M4;10829_10104 M5;11182_10188 M6;
10822_11283 M7;10824_11423 M8;10821_11058 M9;10107_10315 L0;11072_11527 L1;10600_10957 L2;10592_11111 L3;10675_11572 L4;
10351_10583 L5;10375_10696 L6;10678_10105 L7;10115_11254 L8;10268_10237 L9;10771_10871 T0;10767_10591 T1;10017_10945 T2;
10034_10874 T3;10143_11632 T4;10021_11106 T5;10200_11236 T6;10159_10513 T7;10126_10349 T8;11536_10509 T9"""
STD = [s.split() for s in STD.replace("\n", "").split(";")]
BANDS = ["F087", "F106", "F129", "F158", "F184"]
DL_J = [-.00000194920, .000227641, -.0103332, .232771, -2.74405, 16.3986, -28.3129]  # Dupuy & Liu 2012, MKO J, x = spt-10


def curve(path):
    a = np.loadtxt(gzip.open(path, "rt"), comments="#")
    return a[:, 0], a[:, 1]


filt = {b: curve(os.path.join(d, f"Roman-WFI_{b}.txt.gz")) for b in BANDS}
filt["MKOJ"] = curve(os.path.join(d, "mko_j.txt.gz"))


def abmag_rel(w, f, band):
    lw, lt = filt[band]
    if w.min() > lw[lt > 0.01 * lt.max()].min() or w.max() < lw[lt > 0.01 * lt.max()].max():
        return np.nan  # spectrum does not cover the band
    t = np.interp(w, lw, lt, left=0, right=0)
    num = np.trapezoid(f * t * w, w)
    den = np.trapezoid(t / w, w)  # c and unit constants cancel in colours
    return -2.5 * np.log10(num / den)


def sptnum(s):
    return {"M": 10, "L": 20, "T": 30}[s[0]] + float(s[1:])


rows = []
for fn, spt in STD:
    a = fits.getdata(os.path.join(d, fn + ".fits.gz"))
    w, f = a[0].astype(float), a[1].astype(float)
    ok = np.isfinite(w) & np.isfinite(f)
    w, f = w[ok], f[ok]
    m = {b: abmag_rel(w, f, b) for b in BANDS + ["MKOJ"]}
    n = sptnum(spt)
    MJ = np.polyval(DL_J, n - 10) if 16 <= n <= 39 else np.nan
    r = dict(spt=spt, sptnum=n, file=fn, wmin=w.min(), wmax=w.max())
    for x, y in zip(BANDS[:-1], BANDS[1:]):
        r[f"{x}-{y}"] = m[x] - m[y]
    r["F087-F129"] = m["F087"] - m["F129"]
    r["F129-MKOJ"] = m["F129"] - m["MKOJ"]
    r["M_MKOJ_DL12"] = MJ
    r["M_F129"] = MJ + r["F129-MKOJ"]
    rows.append(r)

import csv
with open(out, "w", newline="") as fo:
    w = csv.DictWriter(fo, list(rows[0].keys()))
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in r.items()})
hdr = ["spt", "F087-F106", "F106-F129", "F129-F158", "F158-F184", "F129-MKOJ", "M_F129"]
print("  ".join(f"{h:>9}" for h in hdr))
for r in rows:
    print("  ".join(f"{r[h]:9.2f}" if isinstance(r[h], float) else f"{r[h]:>9}" for h in hdr))

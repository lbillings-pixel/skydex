"""Roman colours of public SpeX prism spectra (SPLAT library) for M7-T9, to set colour-box widths from the real scatter
rather than from the 30 standards alone. Selection: QUALITY_FLAG OK; T dwarfs MEDIAN_SNR >= 15 (all of them), M7-L9
MEDIAN_SNR >= 30 with at most 15 random spectra per integer subtype (seed 1084). Class: young (VL-G/INT-G), subdwarf
(METALLICITY_CLASS sd/d/sd/esd/usd), binary (BINARY/SBINARY = Y), field otherwise.

Usage: python -I pf_library.py pf/dl_splat pf/library_colours.csv
"""
import os, sys, urllib.request
import numpy as np, pandas as pd
from astropy.io import fits

d, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
BASE = "https://raw.githubusercontent.com/aburgasser/splat/main/src/splat/resources/Spectra/Public/SPEX-PRISM/"
BANDS = ["F087", "F106", "F129", "F158", "F184"]


def curve(path):
    import gzip
    a = np.loadtxt(gzip.open(path, "rt"), comments="#")
    return a[:, 0], a[:, 1]


filt = {b: curve(os.path.join(d, f"Roman-WFI_{b}.txt.gz")) for b in BANDS}


def mag(w, f, b):
    lw, lt = filt[b]
    edge = lw[lt > 0.01 * lt.max()]
    if w.min() > edge.min() or w.max() < edge.max():
        return np.nan
    t = np.interp(w, lw, lt, left=0, right=0)
    num = np.trapezoid(f * t * w, w)
    return -2.5 * np.log10(num / np.trapezoid(t / w, w)) if num > 0 else np.nan


s = pd.read_csv(os.path.join(d, "spectral_data.csv"), encoding="utf-8-sig", low_memory=False)
o = pd.read_csv(os.path.join(d, "source_data.csv"), encoding="utf-8-sig", low_memory=False)
pub = set(open(os.path.join(d, "public_files.txt")).read().split())
s["gz"] = s.DATA_FILE.astype(str) + ".gz"
s = s[s.gz.isin(pub) & (s.QUALITY_FLAG == "OK")]
s = s.merge(o[["SOURCE_KEY", "NAME", "METALLICITY_CLASS", "BINARY", "SBINARY"]], on="SOURCE_KEY", how="left")
t = s.SPEX_TYPE.astype(str)
s["snr"] = pd.to_numeric(s.MEDIAN_SNR, errors="coerce")
s["letter"], s["sub"] = t.str[0], pd.to_numeric(t.str[1:].str.extract(r"^(\d+\.?\d*)")[0], errors="coerce")
T = s[(s.letter == "T") & (s.snr >= 15)]
ML = s[((s.letter == "L") | ((s.letter == "M") & (s["sub"] >= 7))) & (s.snr >= 30)].copy()
ML["isub"] = ML.letter + ML["sub"].astype(int).astype(str)
ML = ML.groupby("isub", group_keys=False).apply(lambda g: g.sample(min(len(g), 15), random_state=1084))
sel = pd.concat([T, ML])
os.makedirs(os.path.join(d, "lib"), exist_ok=True)
rows = []
for r in sel.itertuples():
    p = os.path.join(d, "lib", r.gz)
    if not os.path.exists(p):
        try:
            urllib.request.urlretrieve(BASE + r.gz, p)
        except Exception as e:
            print("fail", r.gz, e)
            continue
    a = fits.getdata(p)
    w, f = a[0].astype(float), a[1].astype(float)
    ok = np.isfinite(w) & np.isfinite(f)
    m = {b: mag(w[ok], f[ok], b) for b in BANDS}
    grav = str(r.SPEX_GRAVITY_CLASSIFICATION)
    cls = ("subdwarf" if str(r.METALLICITY_CLASS) in ("sd", "d/sd", "esd", "usd")
           else "binary" if "Y" in (str(r.BINARY), str(r.SBINARY))
           else "young" if grav in ("VL-G", "INT-G") else "field")
    num = {"M": 10, "L": 20, "T": 30}[r.letter] + r.sub
    rows.append(dict(file=r.DATA_FILE, name=r.NAME, spt=r.SPEX_TYPE, sptnum=num, cls=cls, snr=r.snr,
                     **{f"{x}-{y}": m[x] - m[y] for x, y in zip(BANDS[:-1], BANDS[1:])}))
L = pd.DataFrame(rows)
L.to_csv(out, index=False, float_format="%.3f")
print(len(L), "spectra;", L.cls.value_counts().to_dict())
L["grp"] = np.where(L.sptnum >= 34, "T4-T9", np.where(L.sptnum >= 30, "T0-T3.5", np.where(L.sptnum >= 20, "L", "M7-M9")))
print(L[L.cls == "field"].groupby("grp")[["F087-F106", "F106-F129", "F129-F158", "F158-F184"]].describe(percentiles=[.05, .5, .95]).round(2).T.to_string())

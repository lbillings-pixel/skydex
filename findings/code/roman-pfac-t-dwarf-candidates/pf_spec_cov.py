"""Pixel positions of the PFAC candidates in every program-1088 grism/prism and program-1084 prism detector-exposure.
Each exposure's _wcs.asdf carries the IMAGING gwcs (no dispersion model), so (x, y) here is where the source would
land undispersed; the trace offset, direction and length are measured separately (pilot, pf/PLAN.md "SPECTRA").
Writes one row per candidate x detector-exposure whose undispersed position falls within `--margin` px of the detector
(it may sit just off the detector while its trace is on it), with exposure metadata.
Usage: python -I pf_spec_cov.py <out.csv> <wcs_dir> [<wcs_dir> ...]   (candidates from pf/candidates_final.csv)"""
import glob, os, sys, warnings
warnings.filterwarnings("ignore")
import asdf
import numpy as np, pandas as pd

MARGIN = 1200  # px: a grism trace is ~860 px long, so keep positions up to this far off the detector
C = pd.read_csv("pf/candidates_final.csv")
rows, nfile = [], 0
for d in sys.argv[2:]:
    for f in sorted(glob.glob(os.path.join(d, "*.asdf"))):
        nfile += 1
        with asdf.open(f, lazy_load=False) as af:
            rom = af.tree["roman"]
            w = rom["wcs_l2"] if "wcs_l2" in rom else rom["wcs"]
            m = rom["meta"]
            x, y = w.invert(C.ra.values, C.dec.values, with_bounding_box=False)
            x, y = np.asarray(x, float), np.asarray(y, float)
            ex, ins = m["exposure"], m["instrument"]
            fn = m["filename"]
            for i in np.where((x > -0.5 - MARGIN) & (x < 4087.5 + MARGIN) & (y > -0.5 - MARGIN) & (y < 4087.5 + MARGIN))[0]:
                rows.append(dict(name=C.name.iat[i], tier=C.tier.iat[i], m_f129=round(float(C.m_f129.iat[i]), 2),
                                 element=str(ins["optical_element"]).lower(), program=fn[1:6], visit=fn.split("_")[0],
                                 exp=fn.split("_")[1], det=str(ins["detector"]).lower(), x=round(x[i], 2), y=round(y[i], 2),
                                 on_det=bool(-0.5 <= x[i] <= 4087.5 and -0.5 <= y[i] <= 4087.5),
                                 exptime=round(float(ex["exposure_time"]), 2), start=str(ex["start_time"])[:19],
                                 eng_q=str(ex.get("engineering_quality", "")), pa_aperture=round(float(m["pointing"]["pa_aperture"]), 3),
                                 wcs_file=os.path.basename(f), key_stem=fn.replace("_wcs.asdf", "")))
O = pd.DataFrame(rows)
O.to_csv(sys.argv[1], index=False)
print(f"{nfile} wcs files; {len(O)} candidate x detector-exposure rows within {MARGIN} px of a detector; "
      f"{int(O.on_det.sum())} with the undispersed position on the detector")
print(O[O.on_det].groupby(["program", "element", "tier"]).name.agg(["size", "nunique"]).to_string())

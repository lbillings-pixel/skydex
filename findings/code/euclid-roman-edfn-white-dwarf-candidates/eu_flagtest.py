"""Are Roman detections with pixel DQ flags usable for astrometry? Flagged detections are matched (0.12") to Roman objects whose
positions come only from unflagged detections (rom_objects.parquet), and their residuals are compared with unflagged ones
(leave-in: unflagged residuals are slightly optimistic because they helped define the median). Per flag bit, by magnitude.
Usage: python -I eu_flagtest.py <caldir>"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
cd = sys.argv[1]
R = pd.read_parquet(os.path.join(cd, "rom_det.parquet"), columns=["xa", "ya", "mag", "image_flags", "is_extended"])
RO = pd.read_parquet(os.path.join(cd, "rom_objects.parquet"))
RO = RO[(RO.rn >= 5) & (RO.rext < 0.5)]
R = R[np.isfinite(R.xa) & (R.is_extended == 0)]
d, j = cKDTree(np.c_[RO.rx, RO.ry]).query(np.c_[R.xa, R.ya], distance_upper_bound=0.12)
ok = np.isfinite(d); R = R[ok].copy(); j = j[ok]
R["dx"] = (R.xa.values - RO.rx.values[j]) * 1000; R["dy"] = (R.ya.values - RO.ry.values[j]) * 1000
f = R.image_flags.astype("int64").values
mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) > 20 else np.nan
bits = {"none": f == 0, "JUMP_DET only": f == 4, "WARM only": f == 4096, "HOT only": f == 2048,
        "OTHER_BAD only": f == (1 << 30), "JUMP+WARM": f == 4 + 4096, "any SATURATED": (f & 2) > 0, "any flags": f != 0}
print("robust residual scatter per axis (mas) by Roman mag; n in brackets")
for lo, hi in ((17, 19), (19, 20), (20, 21), (21, 22), (22, 23), (23, 24)):
    m = (R.mag >= lo) & (R.mag < hi)
    print(f"mag {lo}-{hi}: " + "  ".join(f"{k} {mad(R.dx[m & v]):.1f}/{mad(R.dy[m & v]):.1f} [{(m & v).sum()}]" for k, v in bits.items()))

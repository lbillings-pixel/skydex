"""Pointing systematics for Dataset K: the three FACE attitude files (MAST) and the per-exposure guide-star
jitter recorded in each L2 header (meta.guide_star, via S3 range reads of the WFI01 _cal.asdf).

Usage: python -I jitter.py <download_dir> <outdir>
Writes <outdir>/jitter_exposures.csv and jitter.txt.
"""
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

from romankit import face, mast, s3

VISITS = ("r0108301001001001001", "r0108301002001001001", "r0108301003001001001")
FIELDS = {k: re.compile(k + r": ([-\d.eE]+)") for k in ("jitter_major", "jitter_minor", "jitter_position_angle")}


def hdr(job):
    visit, filt, exp, det = job
    t = s3.asdf_header_text(s3.l2_key(visit, exp, det, filt, "cal"), 60000)  # meta.guide_star is in the cal header, not the wcs one
    row = {"visit": visit, "exp": exp, "filt": filt, "det": det}
    for k, rx in FIELDS.items():
        m = rx.search(t)
        row[k] = float(m.group(1)) if m else np.nan
    q = re.search(r"jitter_quality: (\w+)", t)
    row["jitter_quality"] = q.group(1) if q else ""
    return row


def main():
    dl, out = Path(sys.argv[1]), Path(sys.argv[2])
    dl.mkdir(parents=True, exist_ok=True)
    rows = mast.query_exposures("r0108301*_0001_wfi01*")
    prods = mast.product_list(rows)
    fp = prods[[str(f).endswith("_face.asdf") for f in prods["filename"]]]
    if not all((dl / f).exists() for f in fp["filename"]):
        mast.download(fp, str(dl))
    lines = []
    for f in sorted(fp["filename"]):
        df, meta = face.read_face(str(dl / f))
        s = face.summary(df)
        v = df[df["valid"]]
        q = df["attitude_estimate_quality"].value_counts().to_dict() if "attitude_estimate_quality" in df else {}
        lines.append(f"{f}: span {(v.t.max() - v.t.min()) / 3600:.2f} h, {s['n']} valid samples, dt {s['dt_median_s']:.3f} s; "
                     + ", ".join(f"{k}={s[k]:.3g}" for k in s if k.endswith(("_rms", "_peak_hz", "_peak_amp"))) + f"; quality {q}")
    jobs = []
    for visit, filt, n in zip(VISITS, ("f146", "f106", "f158"), (24, 48, 48)):
        jobs += [(visit, filt, e, d) for e in range(1, n + 1) for d in range(1, 19)]
    with ThreadPoolExecutor(24) as ex:
        A = pd.DataFrame(list(ex.map(hdr, jobs)))
    # only the detector(s) holding the guide window carry non-zero jitter values
    gw = A[A.jitter_major > 0]
    J = gw.sort_values("det").groupby(["visit", "exp"]).first().reset_index()
    J["gw_detectors"] = gw.groupby(["visit", "exp"])["det"].apply(lambda s: ",".join(map(str, sorted(s)))).values
    J.to_csv(out / "jitter_exposures.csv", index=False)
    g = J.groupby("filt")[["jitter_major", "jitter_minor"]].describe(percentiles=[0.5, 0.9]).round(2)
    with open(out / "jitter.txt", "w", encoding="utf-8") as fh:
        fh.write("FACE files (angles as stored; delta/epsilon/zeta appear to be radians: 1e-8 rad = 2.06 mas)\n")
        fh.write("\n".join(lines) + "\n\nPer-exposure guide-star jitter from L2 headers (mas):\n" + g.to_string() + "\n")
        fh.write("guide-window detectors: " + str(J.gw_detectors.value_counts().to_dict()) + "\n")
        fh.write("jitter_quality: " + str(J.jitter_quality.value_counts().to_dict()) + "\n")
    print(open(out / "jitter.txt", encoding="utf-8").read())


if __name__ == "__main__":
    main()

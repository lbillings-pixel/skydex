"""Shape check for vetting (V2 'extended in the stack'): for each member detection of an object, its catalogue fwhm,
sharpness, psf_gof and is_extended, compared with detections in the same catalogue file within +-0.5 mag that are not
flagged extended and have psf_flags == 0 (the local point-source reference). Reports the median ratio
fwhm / reference fwhm and the fraction of members flagged extended. Prints only the anonymous id.

Usage: uv run --no-sync python tools/vet_shape.py outputs/phaseD/vetting data/groups data/cats V01 [V02 ...]
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

COLS = ["ra_psf", "dec_psf", "ra", "dec", "psf_flux", "fwhm", "sharpness", "psf_gof", "is_extended", "psf_flags"]


def main():
    vdir, gdir, cdir = sys.argv[1:4]
    key = pd.read_csv(os.path.join(vdir, "_key.csv")).set_index("vid")
    D = pd.read_parquet(os.path.join(gdir, "det_f146.parquet"))
    foot = pd.read_csv(os.path.join(gdir, "foot_f146.csv"))
    vra, vdec = vega_at(EPOCH)
    for vid in sys.argv[4:]:
        k = key.loc[vid]
        mem = D[D.g == k.g]
        rows = []
        for fi in mem.fi.unique():
            t = pq.read_table(os.path.join(cdir, foot.name.iloc[fi]), columns=COLS).to_pandas()
            ra = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
            de = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
            x, y = tp(ra.values, de.values, vra, vdec)
            t["mag"] = -2.5 * np.log10(t.psf_flux.clip(lower=1e-9)) + 31.4
            d, j = cKDTree(np.c_[x, y]).query([k.x, k.y])
            if d > 0.3:
                continue
            o = t.iloc[j]
            ref = t[(t.mag - o.mag).abs().le(0.5) & ~t.is_extended & (t.psf_flags == 0)]
            ref = ref.drop(index=t.index[j], errors="ignore")
            rows.append(dict(fwhm=o.fwhm, fwhm_ref=ref.fwhm.median(), sharp=o.sharpness, sharp_ref=ref.sharpness.median(),
                             gof=o.psf_gof, gof_ref=ref.psf_gof.median(), ext=bool(o.is_extended), nref=len(ref)))
        r = pd.DataFrame(rows)
        print(f"{vid}: n={len(r)}  fwhm/ref median {np.median(r.fwhm / r.fwhm_ref):.2f} (16-84% "
              f"{np.percentile(r.fwhm / r.fwhm_ref, 16):.2f}-{np.percentile(r.fwhm / r.fwhm_ref, 84):.2f}); "
              f"sharpness {r.sharp.median():.3f} vs ref {r.sharp_ref.median():.3f}; psf_gof {r.gof.median():.2f} vs ref "
              f"{r.gof_ref.median():.2f}; flagged extended {r.ext.mean():.2f}; ref n/file ~{int(r.nref.median())}")


if __name__ == "__main__":
    main()

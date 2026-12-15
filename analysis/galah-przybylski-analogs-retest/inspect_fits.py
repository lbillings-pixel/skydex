"""Print the HDU structure, headers and column summary of a FITS file (inspection only)."""
import sys
from astropy.io import fits
import numpy as np
with fits.open(sys.argv[1]) as h:
    h.info()
    for i, hdu in enumerate(h):
        print("=== HDU", i, hdu.name)
        hd = hdu.header
        for k in list(hd.keys())[:60]:
            print(f"  {k} = {hd[k]!r}"[:120])
        if hdu.data is not None and hasattr(hdu, "columns"):
            for c in hdu.columns:
                v = np.asarray(hdu.data[c.name])
                print("  col", c.name, c.format, v.shape, np.nanmin(v) if v.dtype.kind in "fi" else "", np.nanmax(v) if v.dtype.kind in "fi" else "")

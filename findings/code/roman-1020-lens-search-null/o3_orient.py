"""Sky orientation of a cell's pixel grid from its catalogue: least-squares fit of (dRA cos dec, dDec) in arcsec
against (dx, dy) in pixels. Usage: python -I o3_orient.py <cell>"""
import sys, numpy as np, pandas as pd
c = pd.read_parquet(f"o3/cat/{sys.argv[1]}_f158.parquet", columns=["x_centroid", "y_centroid", "ra_centroid", "dec_centroid"]).dropna()
x0, y0, r0, d0 = c.x_centroid.mean(), c.y_centroid.mean(), c.ra_centroid.mean(), c.dec_centroid.mean()
A = np.c_[c.x_centroid - x0, c.y_centroid - y0]; E = (c.ra_centroid - r0) * np.cos(np.radians(d0)) * 3600; N = (c.dec_centroid - d0) * 3600
(a, b), *_ = np.linalg.lstsq(A, E, rcond=None); (p, q), *_ = np.linalg.lstsq(A, N, rcond=None)
print(f"{sys.argv[1]}: East (arcsec) = {a:+.4f} dx {b:+.4f} dy ; North = {p:+.4f} dx {q:+.4f} dy ; det {a * q - b * p:+.5f} "
      f"({'mirror (N up E left when y is up)' if a * q - b * p < 0 else 'no mirror'}); north is {np.degrees(np.arctan2(p, q)):+.2f} deg from +y towards +x")

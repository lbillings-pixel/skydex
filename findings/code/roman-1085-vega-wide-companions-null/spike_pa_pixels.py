"""Phase B5: sky position angles and widths of Vega's diffraction spikes, from the pixels of one calibrated exposure
with Vega near the detector centre.

Reads the L2 _cal.asdf (data, dq, wcs). Converts every pixel to the tangent plane at Vega, keeps 0.6-3.0 arcmin from
Vega, and takes the median surface brightness in 0.2 deg position-angle bins (east of north) per radius ring. Spikes are
the PA bins whose ring-normalised median exceeds the ring's median by > 10 MAD in at least 3 of 5 rings. Adjacent bins
are merged; each spike's centre and full width at the 10-MAD level are reported.

Usage: uv run --no-sync python tools/spike_pa_pixels.py <cal.asdf> outputs/phaseB/spike_pa.csv
"""
import sys

import asdf
import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402


def main():
    src, out = sys.argv[1], sys.argv[2]
    vra, vdec = vega_at(EPOCH)
    with asdf.open(src, lazy_load=False, memmap=False) as af:
        m = af["roman"]
        data = np.asarray(m["data"], float)
        dq = np.asarray(m["dq"])
        w = m["meta"]["wcs"]
        yy, xx = np.mgrid[0:data.shape[0]:2, 0:data.shape[1]:2]
        ra, dec = w(xx.astype(float), yy.astype(float))
    d = data[::2, ::2]
    q = dq[::2, ::2]
    x, y = tp(ra, dec, vra, vdec)
    r = np.hypot(x, y) / 60
    pa = np.degrees(np.arctan2(x, y)) % 360
    ok = (q == 0) & np.isfinite(d) & (r > 0.6) & (r < 3.0)
    edges = np.arange(0, 360.01, 0.2)
    rings = [(0.6, 1.0), (1.0, 1.4), (1.4, 1.9), (1.9, 2.4), (2.4, 3.0)]
    hits = np.zeros(len(edges) - 1, int)
    prof = {}
    for a, b in rings:
        s = ok & (r >= a) & (r < b)
        idx = np.digitize(pa[s], edges) - 1
        med = np.array([np.median(d[s][idx == i]) if (idx == i).sum() >= 20 else np.nan for i in range(len(edges) - 1)])
        base = np.nanmedian(med)
        mad = np.nanmedian(np.abs(med - base)) * 1.4826
        z = (med - base) / mad
        prof[(a, b)] = z
        hits += np.nan_to_num(z) > 10
    spike = hits >= 3
    cen = edges[:-1] + 0.1
    groups, cur = [], []
    for i, s in enumerate(spike):
        if s:
            cur.append(cen[i])
        elif cur:
            groups.append(cur)
            cur = []
    if cur:
        groups.append(cur)
    if len(groups) > 1 and spike[0] and spike[-1]:  # wrap-around
        groups[0] = groups.pop() + groups[0]
    rows = []
    for g in groups:
        g = np.array(g)
        c = np.degrees(np.arctan2(np.mean(np.sin(np.radians(g))), np.mean(np.cos(np.radians(g))))) % 360
        rows.append(dict(pa_center=round(c, 2), width_deg=round(len(g) * 0.2, 2), n_bins=len(g)))
    t = pd.DataFrame(rows).sort_values("pa_center")
    t.to_csv(out, index=False)
    print(f"pixels used: {ok.sum()}; spikes found: {len(t)}")
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()

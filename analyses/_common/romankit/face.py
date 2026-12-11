"""Read Roman L1 FACE files (`*_face.asdf`, model L1FaceGuidewindowModel): the attitude estimate from the
fine guidance system, sampled ~5 Hz. For Dataset K one file covers a whole
visit.

face_data keys (2026-12 products): centroid_times, delta, epsilon, zeta (attitude angles), *_var,
delta2/epsilon2, num_stars_used, attitude_estimate_quality, horizontal_variance, vertical_variance,
num_centroid_cycles, fgs_op_phase, ...
The unit of delta/epsilon/zeta is not documented in the file; `summary()` reports them as stored.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def read_face(path: str) -> tuple[pd.DataFrame, dict]:
    """Return (samples, meta). samples: one row per FGS attitude sample with column t (UTC unix seconds),
    the per-sample arrays of face_data, and `valid` (False for placeholder samples, whose time is the
    1958 epoch and whose angles are 0, e.g. during acquisition)."""
    import asdf
    with asdf.open(path, lazy_load=False, memmap=False) as f:
        r = f.tree["roman"]
        meta = {k: (v if isinstance(v, (int, float, str, list, dict)) else str(v)) for k, v in r["meta"].items()}
        fd = r["face_data"]
        times = fd["centroid_times"]
        n = len(times)
        cols = {"t": np.array([float(t.unix) for t in times])}
        for k, v in fd.items():
            if k == "centroid_times" or isinstance(v, dict):
                continue
            a = np.asarray(v)
            if a.ndim == 1 and len(a) == n:
                cols[k] = a
    df = pd.DataFrame(cols)
    df["valid"] = df["t"] > 946684800.0  # after 2000-01-01
    if "num_stars_used" in df:
        df["valid"] &= df["num_stars_used"] > 0
    return df, meta


def summary(df: pd.DataFrame, cols=("delta", "epsilon", "zeta")) -> dict:
    """Sampling interval, rms of each angle after removing a linear trend, and the amplitude of the
    strongest periodic term between 0.05 and 0.5 Hz (the commissioning 0.1 Hz pitch oscillation)."""
    out = {}
    if "valid" in df:
        df = df[df["valid"]]
    t = df["t"].to_numpy(float)
    t = t - t[0]
    out["n"] = len(t)
    out["dt_median_s"] = float(np.median(np.diff(t))) if len(t) > 1 else np.nan
    for c in cols:
        if c not in df:
            continue
        y = df[c].to_numpy(float)
        ok = np.isfinite(y)
        if ok.sum() < 10:
            continue
        p = np.polyfit(t[ok], y[ok], 1)
        r = y[ok] - np.polyval(p, t[ok])
        out[f"{c}_rms"] = float(np.std(r))
        f = np.linspace(0.05, 0.5, 451)
        w = 2 * np.pi * f
        tt = t[ok]
        amp = np.hypot((r[:, None] * np.cos(np.outer(tt, w))).sum(0), (r[:, None] * np.sin(np.outer(tt, w))).sum(0)) * 2 / len(tt)
        k = int(np.argmax(amp))
        out[f"{c}_peak_hz"] = float(f[k])
        out[f"{c}_peak_amp"] = float(amp[k])
    return out

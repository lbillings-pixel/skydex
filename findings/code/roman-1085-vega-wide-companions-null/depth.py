"""Phase A: single-exposure point-source depth of program 1085 from the pipeline L4 catalogues.

For a sample of exposure x detector catalogues per filter (spread over separation from Vega), takes PSF fluxes of
compact sources (is_extended false, psf_flags == 0) and finds the AB magnitude where the median S/N (psf_flux /
psf_flux_err) falls to 5 and to 10 (running median in 0.25 mag bins). Fluxes are assumed to be in nJy (the romancal
1.2 catalogue convention; checked below against kron_abmag).

Usage: uv run --no-sync python tools/depth.py outputs/phaseA/footprints.csv outputs/phaseA/depth.csv [n_per_filter]
"""
import csv
import random
import sys

import fsspec
import numpy as np
import pyarrow.parquet as pq

BASE = "https://stpubdata.s3.amazonaws.com/roman/public/1085/L4/"
COLS = ["psf_flux", "psf_flux_err", "kron_flux", "kron_abmag", "is_extended", "psf_flags"]


def read(name):
    with fsspec.open(BASE + name, "rb", block_size=4 * 2**20) as f:
        return pq.read_table(f, columns=COLS).to_pandas()


def lim(mag, snr, target):
    bins = np.arange(18, 28.01, 0.25)
    med = []
    for a in bins:
        s = snr[(mag >= a) & (mag < a + 0.25)]
        med.append(np.median(s) if len(s) >= 10 else np.nan)
    med = np.array(med)
    ok = np.where(np.isfinite(med) & (med >= target))[0]
    if len(ok) == 0:
        return np.nan
    i = ok[-1]
    return bins[i] + 0.25 if i + 1 < len(bins) else np.nan


def main():
    fp, out = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    rows = list(csv.DictReader(open(fp)))
    random.seed(1085)
    res = []
    for flt in ("f062", "f087", "f146"):
        rs = [r for r in rows if r["filt"] == flt]
        far = [r for r in rs if float(r["sep_min_deg"]) > 0.25]
        mid = [r for r in rs if 0.05 < float(r["sep_min_deg"]) <= 0.25]
        on = [r for r in rs if r["vega_on_det"] == "1"]
        for grp, pool in (("far>0.25deg", far), ("mid", mid), ("vega_det", on)):
            for r in random.sample(pool, min(n // 2 if grp != "far>0.25deg" else n, len(pool))):
                name = f"{r['visit']}_{r['exp']}_{r['det']}_{flt}_cat.parquet"
                d = read(name)
                d = d[(~d.is_extended) & (d.psf_flags == 0) & (d.psf_flux > 0) & (d.psf_flux_err > 0)]
                mag = -2.5 * np.log10(d.psf_flux.values) + 31.4
                snr = (d.psf_flux / d.psf_flux_err).values
                chk = d[np.isfinite(d.kron_abmag) & (d.kron_flux > 0)]
                off = np.median(-2.5 * np.log10(chk.kron_flux) + 31.4 - chk.kron_abmag) if len(chk) else np.nan
                res.append(dict(filter=flt, group=grp, file=name, sep_min_deg=r["sep_min_deg"], n_compact=len(d),
                                m5=lim(mag, snr, 5), m10=lim(mag, snr, 10), nJy_check_offset=round(off, 3)))
                print(res[-1], flush=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res[0]))
        w.writeheader()
        w.writerows(res)
    import pandas as pd
    t = pd.DataFrame(res)
    print(t.groupby(["filter", "group"])[["m5", "m10", "n_compact"]].median())


if __name__ == "__main__":
    main()

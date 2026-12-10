"""Read the YAML header of one *_wcs.asdf per exposure (HTTP Range, first 12 KB) and tabulate.

Usage: python -I exposures.py <inventory_dir> <out.tsv>
"""
import glob
import gzip
import re
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

BASE = "https://stpubdata.s3.amazonaws.com/"
NAME = re.compile(r"(r\d{19})_(\d{4})_(wfi\d{2})_([a-z0-9]+)_wcs\.asdf$")

FIELDS = {
    "title": r"title: '?([^'\n}]+)",
    "pi": r"investigator_name: '?([^'\n}]+?)'?,",
    "start": r"exposure:.*?start_time: !time/time-1\.4\.0 (\S+)",
    "exptime": r"\n\s+exposure_time: ([\d.]+)",
    "exptype": r"truncated: \w+\s+type: (\w+)",
    "ma_table": r"ma_table_name: (\S+)",
    "eng_q": r"engineering_quality: (\S+)",
    "target_ra": r"target_ra: ([-\d.eE]+)",
    "target_dec": r"target_dec: ([-\d.eE]+)",
    "ra_ref": r"ra_ref: ([-\d.eE]+)",
    "dec_ref": r"dec_ref: ([-\d.eE]+)",
    "pa_v3": r"pa_v3: ([-\d.eE]+)",
    "visit_type": r"visit:.*?\n\s+type: (\w+)",
    "defocus": r"wfi_acm_z_defocus_size: ([-\d.eE]+)",
    "nexp": r"nexposures: (\d+)",
    "dither": r"primary_name: (\S+)",
    "wcs_status": r"wcs_fit_results:.*?status: (\w+)",
    "nmatch": r"nmatches: (\d+)",
    "parallel": r"wfi_parallel: (\w+)",
}
RX = {k: re.compile(v, re.S) for k, v in FIELDS.items()}


def fetch(job):
    key, visit, exp, det, filt = job
    req = urllib.request.Request(BASE + key, headers={"Range": "bytes=0-13999"})
    txt = None
    for _ in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                txt = r.read().decode("latin-1")
            break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if txt is None:
        return [visit, exp, det, filt] + ["ERR:" + err] + [""] * (len(FIELDS) - 1)
    out = [visit, exp, det, filt]
    for k in FIELDS:
        m = RX[k].search(txt)
        out.append(m.group(1).strip() if m else "")
    return out


def main():
    inv, outp = sys.argv[1], sys.argv[2]
    first = {}
    for path in glob.glob(inv + "/keys_*_L2.tsv.gz"):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            for line in fh:
                key = line.split("\t", 1)[0]
                m = NAME.search(key)
                if not m:
                    continue
                visit, exp, det, filt = m.groups()
                k = (visit, exp)
                if k not in first or det < first[k][3]:
                    first[k] = (key, visit, exp, det, filt)
    jobs = sorted(first.values())
    print("exposures:", len(jobs), flush=True)
    with ThreadPoolExecutor(32) as ex, open(outp, "w", encoding="utf-8") as fh:
        fh.write("\t".join(["visit", "exp", "det", "filt"] + list(FIELDS)) + "\n")
        for i, row in enumerate(ex.map(fetch, jobs)):
            fh.write("\t".join(row) + "\n")
            if i % 2000 == 0:
                print(i, flush=True)


if __name__ == "__main__":
    main()

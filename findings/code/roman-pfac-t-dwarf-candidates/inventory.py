"""Walk s3://stpubdata/roman/public/ over anonymous HTTPS and summarise each program.

Usage: python -I inventory.py <outdir>
Writes <outdir>/keys_<pid>.tsv.gz (key, size, last_modified) and <outdir>/summary.json.
"""
import gzip
import json
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://stpubdata.s3.amazonaws.com/"
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"


def list_page(prefix, token=None, delimiter=None):
    q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
    if delimiter:
        q["delimiter"] = delimiter
    if token:
        q["continuation-token"] = token
    url = BASE + "?" + urllib.parse.urlencode(q)
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return ET.fromstring(r.read())
        except Exception as e:  # noqa: BLE001
            err = e
    raise RuntimeError(f"listing failed for {prefix}: {err}")


def walk(prefix):
    token = None
    while True:
        root = list_page(prefix, token)
        for c in root.findall(NS + "Contents"):
            yield c.find(NS + "Key").text, int(c.find(NS + "Size").text), c.find(NS + "LastModified").text
        if root.find(NS + "IsTruncated").text != "true":
            return
        token = root.find(NS + "NextContinuationToken").text


L2_RE = re.compile(r"r(\d{5})(\d{2})(\d{3})(\d{3})(\d{3})(\d{3})_(\d{4})_(wfi\d{2})_([a-z0-9]+)_(.+)$")
L3_RE = re.compile(r"r(\d{5})_([a-z]+)_([a-z0-9]+)_([0-9a-z]+)_([a-z0-9]+)_(.+)$")


def do_prefix(args):
    pid, level, outdir = args
    prefix = f"roman/public/{pid}/{level}/"
    s = {
        "n": 0, "bytes": 0, "suffix": Counter(), "suffix_bytes": Counter(), "filters": Counter(),
        "detectors": set(), "visits": set(), "exposures": set(), "cells": set(), "l3_kinds": Counter(),
        "unparsed": 0, "unparsed_examples": [],
    }
    path = Path(outdir) / f"keys_{pid}_{level}.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for key, size, lm in walk(prefix):
            fh.write(f"{key}\t{size}\t{lm}\n")
            name = key.rsplit("/", 1)[1]
            s["n"] += 1
            s["bytes"] += size
            m = L2_RE.match(name)
            if m:
                _, ep, pas, seg, obs, vis, exp, det, filt, suf = m.groups()
                s["suffix"][suf] += 1
                s["suffix_bytes"][suf] += size
                s["filters"][filt] += 1
                s["detectors"].add(det)
                s["visits"].add(ep + pas + seg + obs + vis)
                s["exposures"].add(ep + pas + seg + obs + vis + "_" + exp)
                continue
            m = L3_RE.match(name)
            if m:
                _, kind, vid, cell, filt, suf = m.groups()
                s["suffix"][suf] += 1
                s["suffix_bytes"][suf] += size
                s["filters"][filt] += 1
                s["cells"].add(cell)
                s["l3_kinds"][kind] += 1
                continue
            s["unparsed"] += 1
            if len(s["unparsed_examples"]) < 5:
                s["unparsed_examples"].append(name)
    out = dict(s)
    out["detectors"] = len(s["detectors"])
    out["visits"] = len(s["visits"])
    out["visit_ids"] = sorted(s["visits"])[:400]
    out["exposures"] = len(s["exposures"])
    out["cells"] = len(s["cells"])
    for k in ("suffix", "suffix_bytes", "filters", "l3_kinds"):
        out[k] = dict(s[k])
    return pid, level, out


def main():
    outdir = sys.argv[1]
    Path(outdir).mkdir(parents=True, exist_ok=True)
    root = list_page("roman/public/", delimiter="/")
    pids = [p.find(NS + "Prefix").text.split("/")[2] for p in root.findall(NS + "CommonPrefixes")]
    jobs = []
    for pid in pids:
        r = list_page(f"roman/public/{pid}/", delimiter="/")
        levels = [p.find(NS + "Prefix").text.split("/")[3] for p in r.findall(NS + "CommonPrefixes")]
        loose = [c.find(NS + "Key").text for c in r.findall(NS + "Contents")]
        if loose:
            print("loose keys in", pid, loose[:5], flush=True)
        jobs += [(pid, lv, outdir) for lv in levels]
    summary = defaultdict(dict)
    with ThreadPoolExecutor(16) as ex:
        for pid, level, out in ex.map(do_prefix, jobs):
            summary[pid][level] = out
            print(pid, level, out["n"], f"{out['bytes'] / 1e9:.1f} GB", flush=True)
    Path(outdir, "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()

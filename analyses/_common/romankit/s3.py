"""Anonymous HTTPS access to the public Roman bucket s3://stpubdata/roman/public/ (region us-east-1).

Layout (checked 2026-12-11): roman/public/<pid>/L2/<file> (cal, wcs, preview, thumb), .../L4/<file> (cat.parquet,
segm.asdf), .../L3/r<pid>_p_v<visit>_<skycell>_<filter>_{coadd.asdf,asn.json,...} (per-visit skycell coadds). Flat: no visit folders.
File names: r<ppppp><cc><aaa><sss><ooo><vvv>_<eeee>_wfiNN_<filter>_<suffix>
  ppppp program, cc execution plan, aaa pass, sss segment, ooo observation, vvv visit, eeee exposure.
"""
from __future__ import annotations

import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

BASE = "https://stpubdata.s3.amazonaws.com/"
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
NAME_RE = re.compile(r"r(?P<pid>\d{5})(?P<plan>\d{2})(?P<pas>\d{3})(?P<seg>\d{3})(?P<obs>\d{3})(?P<vis>\d{3})"
                     r"_(?P<exp>\d{4})_wfi(?P<det>\d{2})_(?P<filt>[a-z0-9]+)_(?P<suffix>[a-z0-9]+)\.(?P<ext>\w+)$")


def parse_name(name: str) -> dict | None:
    m = NAME_RE.search(name)
    if not m:
        return None
    d = m.groupdict()
    d["visit_id"] = "r" + "".join(d[k] for k in ("pid", "plan", "pas", "seg", "obs", "vis"))
    return d


def l2_key(visit_id: str, exp: int, det: int, filt: str, suffix: str, ext: str = "asdf") -> str:
    pid = str(int(visit_id[1:6]))
    return f"roman/public/{pid}/L2/{visit_id}_{exp:04d}_wfi{det:02d}_{filt.lower()}_{suffix}.{ext}"


def l4_cat_key(visit_id: str, exp: int, det: int, filt: str) -> str:
    pid = str(int(visit_id[1:6]))
    return f"roman/public/{pid}/L4/{visit_id}_{exp:04d}_wfi{det:02d}_{filt.lower()}_cat.parquet"


def _list_page(prefix, token=None, delimiter=None):
    q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
    if delimiter:
        q["delimiter"] = delimiter
    if token:
        q["continuation-token"] = token
    url = BASE + "?" + urllib.parse.urlencode(q)
    err = None
    for _ in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return ET.fromstring(r.read())
        except Exception as e:  # noqa: BLE001
            err = e
    raise RuntimeError(f"listing failed for {prefix}: {err}")


def walk(prefix: str):
    """Yield (key, size, last_modified) for every object under prefix."""
    token = None
    while True:
        root = _list_page(prefix, token)
        for c in root.findall(NS + "Contents"):
            yield c.find(NS + "Key").text, int(c.find(NS + "Size").text), c.find(NS + "LastModified").text
        if root.find(NS + "IsTruncated").text != "true":
            return
        token = root.find(NS + "NextContinuationToken").text


def range_get(key: str, start: int = 0, stop: int = 13999, timeout: int = 60) -> bytes:
    req = urllib.request.Request(BASE + key, headers={"Range": f"bytes={start}-{stop}"})
    err = None
    for _ in range(4):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            err = e
    raise RuntimeError(f"range read failed for {key}: {err}")


def asdf_header_text(key: str, nbytes: int = 14000) -> str:
    """First nbytes of an ASDF file as text: holds the YAML metadata of *_wcs.asdf and *_cal.asdf."""
    return range_get(key, 0, nbytes - 1).decode("latin-1")


def read_parquet_columns(key: str, columns: list[str], block_size: int = 4 * 2**20):
    """Read selected columns of a remote parquet file by HTTP range requests (needs fsspec + aiohttp)."""
    import fsspec
    import pyarrow.parquet as pq
    with fsspec.open(BASE + key, "rb", block_size=block_size) as f:
        return pq.ParquetFile(f).read(columns=columns)


def download(key: str, path: str, chunk: int = 8 * 2**20) -> int:
    """Stream one object to a local file; returns bytes written."""
    import os
    tmp = path + ".part"
    n = 0
    with urllib.request.urlopen(BASE + key, timeout=120) as r, open(tmp, "wb") as fh:
        while True:
            b = r.read(chunk)
            if not b:
                break
            fh.write(b)
            n += len(b)
    os.replace(tmp, path)
    return n

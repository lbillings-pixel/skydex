"""Stage 2 input: 101 x 101 px stamps from EVERY per-visit L3 coadd (program 1084) covering each stage-1 source, in all five
bands (F158: the DEEP_F158 deepest visits only), by HTTP range reads of the lz4-chunked ASDF data block (as o3_rcut.py).

Pixel position: median x_psf, y_psf of the source's detections (all visits of a skycell share its pixel grid).
Writes <outdir>/<cell>_<sid>.npz with arrays "<filter>_<visit>" and a metadata table (visit, filter, time_mean, exptime).

Usage: python -I pf_stamps.py pf/stage1.csv pf/merged pf/footers.csv <outdir>
"""
import http.client, os, re, struct, sys, threading
import lz4.block, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor

st1, mdir, footf, outdir = sys.argv[1:5]
H, NX, CH = 50, 5000, 4 * 1024 * 1024
DEEP_F158 = 6
CAT = os.environ.get("PF_CAT", "pf/cat")
os.makedirs(outdir, exist_ok=True)
S = pd.read_csv(st1)
F = pd.read_csv(footf)
tl, nbytes = threading.local(), [0]


def rng(key, a, b):
    for attempt in range(5):
        try:
            if not hasattr(tl, "c"):
                tl.c = http.client.HTTPSConnection("stpubdata.s3.amazonaws.com", timeout=120)
            tl.c.request("GET", "/" + key, headers={"Range": f"bytes={a}-{b - 1}"})
            r = tl.c.getresponse()
            d = r.read()
            if r.status in (200, 206):
                nbytes[0] += len(d)
                return d
            raise IOError(r.status)
        except Exception:
            try:
                tl.c.close()
            except Exception:
                pass
            if hasattr(tl, "c"):
                del tl.c
    raise IOError("range request failed: " + key)


def cut(key, size, ix, iy):
    head = rng(key, 0, 600000)
    b = head.find(b"\xd3BLK")
    while b < 0 and len(head) < min(size, 64_000_000):  # some coadds have ASDF trees > 600 kB (fixed 2026-12-11)
        head += rng(key, len(head), min(size, 2 * len(head)))
        b = head.find(b"\xd3BLK")
    if b < 0:
        print("no block", key, flush=True)
        return None
    m = re.search(r"\n  data: !core/ndarray-[^\n]*\n\s+source: (\d+)", head[:b].decode("utf-8", "replace"))
    src = int(m.group(1)) if m else 0
    pos = b
    for _ in range(src):
        h = rng(key, pos, pos + 54)
        hs, alloc = struct.unpack(">H", h[4:6])[0], struct.unpack(">Q", h[14:22])[0]
        pos += 6 + hs + alloc
    h = head[pos:pos + 54] if pos + 54 <= len(head) else rng(key, pos, pos + 54)
    hs, comp, dsize = struct.unpack(">H", h[4:6])[0], h[10:14], struct.unpack(">Q", h[30:38])[0]
    if comp != b"lz4\x00" or dsize != NX * NX * 4:
        return None
    offs, chunks = [pos + 6 + hs], {}

    def chunk(k):
        while len(offs) <= k:
            p = offs[-1]
            d = head[p:p + 4] if p + 4 <= len(head) else rng(key, p, p + 4)
            offs.append(p + 4 + struct.unpack(">I", d)[0])
        if k not in chunks:
            p = offs[k]
            d = rng(key, p, min(size, p + 4 + 4210800 + 4))
            n = struct.unpack(">I", d[:4])[0]
            chunks[k] = lz4.block.decompress(d[4:4 + n])
        return chunks[k]

    if not (H <= ix < NX - H and H <= iy < NX - H):
        return None
    a, e = (iy - H) * NX * 4, (iy + H + 1) * NX * 4
    buf = b"".join(chunk(k) for k in range(a // CH, (e - 1) // CH + 1))
    o = a - (a // CH) * CH
    return np.frombuffer(buf[o:o + (e - a)], dtype="<f4").reshape(2 * H + 1, NX)[:, ix - H:ix + H + 1].copy()


jobs = []
for r in S.itertuples():
    det = pd.read_parquet(os.path.join(mdir, r.cell + "_det.parquet"))
    det = det[det.sid == r.sid]
    ix, iy = int(round(det.x_psf.median())), int(round(det.y_psf.median()))
    fc = F[F.skycell == r.cell].copy()
    # coverage (2026-12-11): a visit covers the source if ITS OWN catalogue has >= 3 detections of any source within
    # 150 px (8") of the position; independent of whether the candidate was detected in that visit
    cat = pd.read_parquet(os.path.join(CAT, r.cell + ".parquet"), columns=["visit", "filter", "x_psf", "y_psf"])
    near = cat[np.hypot(cat.x_psf - ix, cat.y_psf - iy) < 150].groupby(["visit", "filter"]).size()
    cov = {k for k, n in near.items() if n >= 3}
    fc = fc[[(int(v), f) in cov for v, f in zip(fc.visit, fc["filter"])]]
    f158 = fc[fc["filter"] == "f158"].sort_values("exposure_time", ascending=False).head(DEEP_F158)
    fc = pd.concat([fc[fc["filter"] != "f158"], f158])
    for v in fc.itertuples():
        key = v.key.replace("/L4/", "/L3/").replace("_cat.parquet", "_coadd.asdf")
        jobs.append((r.cell, r.sid, ix, iy, v.filter, v.visit, v.time_mean, v.exposure_time, key))
sizes = {}
import gzip
with gzip.open("inv/keys_1084_L3.tsv.gz", "rt") as fh:
    need = {j[-1] for j in jobs}
    for line in fh:
        k, s = line.split("\t")[:2]
        if k in need:
            sizes[k] = int(s)


def run(j):
    cell, sid, ix, iy, filt, visit, t, exp, key = j
    if key not in sizes:
        return j, None
    try:
        return j, cut(key, sizes[key], ix, iy)
    except Exception as e:
        print("fail", key, e, flush=True)
        return j, None


res = {}
with ThreadPoolExecutor(8) as ex:
    for j, a in ex.map(run, jobs):
        res.setdefault((j[0], j[1]), []).append((j, a))
for (cell, sid), lst in res.items():
    arrs, meta = {}, []
    for j, a in lst:
        if a is None:
            continue
        arrs[f"{j[4]}_{j[5]}"] = a.astype(np.float32)
        meta.append(dict(filter=j[4], visit=j[5], time_mean=j[6], exptime=j[7], x=j[2], y=j[3]))
    np.savez_compressed(os.path.join(outdir, f"{cell}_{sid}.npz"), **arrs)
    pd.DataFrame(meta).to_csv(os.path.join(outdir, f"{cell}_{sid}_meta.csv"), index=False)
print(len(res), "sources,", len(jobs), "stamps requested, transferred", round(nbytes[0] / 1e6), "MB")

"""Header and data offset of the first image in a remote FITS file, by byte ranges (fetch.py must be on the path)."""
import fetch
from astropy.io import fits

get = lambda u, a, b: fetch.get(u, headers={"Range": f"bytes={a}-{b - 1}"}, timeout=300)


def head(u):
    a = 0
    for _ in range(4):
        b = b""
        while True:
            b += get(u, a + len(b), a + len(b) + 57600); e = [i for i in range(0, len(b), 80) if b[i:i + 8] == b"END     "]
            if e: break
            assert len(b) < 3e6
        h = fits.Header.fromstring(b[:e[0] + 80].decode("latin1")); off = a + (e[0] // 2880 + 1) * 2880
        if h.get("NAXIS", 0) >= 2: return h, off
        n = 0 if h.get("NAXIS", 0) == 0 else abs(h["BITPIX"]) // 8 * h["NAXIS1"]; a = off + (n + 2879) // 2880 * 2880
    raise SystemExit("no image")

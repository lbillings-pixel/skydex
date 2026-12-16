"""Gaia archive TAP (async) helper. Usage: python tap.py <out.csv> "<ADQL>"   (saves raw reply)."""
import sys
import time
import urllib.parse
import urllib.request

BASE = "https://gea.esac.esa.int/tap-server/tap"
UA = {"User-Agent": "skydex-analysis"}


def _req(url, data=None):
    req = urllib.request.Request(url, data=data, headers=UA)
    return urllib.request.urlopen(req, timeout=300)


def run(query, out, max_wait=3600):
    body = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN",
                                       QUERY=query)).encode()
    with _req(f"{BASE}/async", body) as r:
        job = r.geturl()
    t0 = time.time()
    while True:
        with _req(f"{job}/phase") as r:
            phase = r.read().decode().strip()
        if phase in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > max_wait:
            raise TimeoutError(f"job {job} still {phase}")
        time.sleep(5)
    if phase != "COMPLETED":
        with _req(f"{job}/error") as r:
            raise RuntimeError(f"{phase}: {r.read().decode()[:500]}")
    with _req(f"{job}/results/result") as r:
        data = r.read()
    open(out, "wb").write(data)
    return out


def sync(query, out, tries=8):
    """Synchronous query with exponential backoff on 503/408/errors in the reply. Raises after `tries`."""
    body = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)).encode()
    wait = 20
    last = None
    for _ in range(tries):
        try:
            with _req(f"{BASE}/sync", body) as r:
                data = r.read()
            if data.lstrip().startswith(b"<"):  # VOTable/HTML error instead of csv
                last = data[:300]
            else:
                open(out, "wb").write(data)
                return out
        except Exception as ex:  # noqa
            last = repr(ex)
        time.sleep(wait)
        wait = min(wait * 2, 600)
    raise RuntimeError(f"TAP failed after {tries} tries: {last}")


if __name__ == "__main__":
    run(sys.argv[2], sys.argv[1])
    print(sys.argv[1], sum(1 for _ in open(sys.argv[1], encoding="utf-8")) - 1, "rows")

"""Gaia archive TAP sync helper (csv -> list of dicts)."""
import csv
import io
import time
import urllib.parse
import urllib.request

T = "https://gea.esac.esa.int/tap-server/tap/sync"


def q(adql):
    for k in range(3):
        try:
            d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "query": adql}).encode()
            r = urllib.request.urlopen(urllib.request.Request(T, d, {"User-Agent": "skydex-analysis"}), timeout=300)
            return list(csv.DictReader(io.StringIO(r.read().decode())))
        except Exception as e:
            print("retry", k, e)
            time.sleep(10)
    raise RuntimeError(adql[:200])

"""SIMBAD TAP (CfA mirror) helper."""
import csv, io, time, urllib.parse, urllib.request
U = "https://simbad.harvard.edu/simbad/sim-tap/sync"
def sq(adql):
    for k in range(3):
        try:
            d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
            r = urllib.request.urlopen(urllib.request.Request(U, d, {"User-Agent": "skydex-analysis"}), timeout=120)
            return list(csv.DictReader(io.StringIO(r.read().decode())))
        except Exception as e:
            print("retry", k, e); time.sleep(5)
    raise RuntimeError(adql[:200])

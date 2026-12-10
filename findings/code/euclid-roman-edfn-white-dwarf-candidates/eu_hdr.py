"""Read the primary and first-extension FITS headers of Euclid DR1 MER FINAL-CAT files by HTTP range request
(no table data), and print the keywords that identify the stack: date range, number of inputs, release type, N rows.
Usage: python -I eu_hdr.py <tileid> <out.csv>"""
import sys, re, urllib.request, pandas as pd

B = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com/"
tile, out = sys.argv[1], sys.argv[2]
lst = urllib.request.urlopen(f"{B}?list-type=2&prefix=dr1/catalogs/MER_FINAL_CATALOG/{tile}/", timeout=120).read().decode()
keys = [(k, int(s)) for k, s in re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", lst) if "FINAL-CAT_" in k]

def cards(url, nbytes=2880 * 40):
    rq = urllib.request.Request(url, headers={"Range": f"bytes=0-{nbytes - 1}"})
    b = urllib.request.urlopen(rq, timeout=120).read().decode("ascii", "replace")
    return [b[i:i + 80] for i in range(0, len(b), 80)]

rows = []
for k, size in keys:
    C = cards(B + k)
    d = {"key": k.split("/")[-1], "MB": round(size / 1e6, 1)}
    for c in C:
        m = re.match(r"([A-Z0-9_\-]{1,8})\s*=\s*('?)(.*?)\2\s*(/.*)?$", c.rstrip())
        if m and m.group(1) not in d: d[m.group(1)] = m.group(3).strip().strip("'").strip()
    rows.append(d)
D = pd.DataFrame(rows)
D.to_csv(out, index=False)
keep = [c for c in D.columns if re.search(r"MB|NAXIS2|DATE|MJD|RELEASE|NOBS|NEXP|OBS|VERS|EPOCH|PROC|MODE|TILE|key", c)]
print(D[keep].to_string())
print("ALL KEYS:", list(D.columns))

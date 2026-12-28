"""Gaia stars of the field, in RA slices. usage: getgaia.py <loop/tools> <out.csv>"""
import sys, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
out = Path(sys.argv[2]); rows = []; head = None
for k in range(8):
    a = 32.0 + k * 0.8; q = f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE ra>={a:.2f} AND ra<{a+.8:.2f} AND dec BETWEEN -8.0 AND -2.0 AND phot_g_mean_mag BETWEEN 16 AND 20.8"
    b = fetch.get("https://gea.esac.esa.int/tap-server/tap/sync?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=q)), timeout=600).decode().splitlines()
    assert b[0].startswith("source_id"), b[:3]; head = b[0]; rows += b[1:]; print(k, len(b) - 1, flush=True)
out.write_text(head + "\n" + "\n".join(rows) + "\n"); print("stars", len(rows))

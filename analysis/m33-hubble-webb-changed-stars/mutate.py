"""Change the page in one place at a time and see whether verify.py notices. usage: mutate.py <verify.py> <attachments> <entry.md>"""
import re, subprocess, sys, tempfile
from pathlib import Path
t = Path(sys.argv[3]).read_text("utf8"); M = [("about 17.9 (converted", "about 17.5 (converted"), ("1.9-2.0 mag fainter", "2.1-2.6 mag fainter"), ("lost 2.15 mag", "lost 2.51 mag"), ("so it has not vanished", "so it has nearly vanished"), ("Part of the 1.5 micron drop may be normal pulsation. ", ""), ("The cause is open: new dust", "The cause is new dust"), ("roughly 800-960 days", "933 days"), ("| 1.79 | 554 |", "| 1.97 | 554 |"), ("| Jan 2024 | F770W (7.7) | F770W (7.7) | 0.58 | 8 | 0.07 |\n", ""), ("do not overlap", "overlap"), ("None of 10,817", "None of 18,017"), ("21 are foreground", "12 are foreground"), ("The tests of this star were chosen after we had seen it.", ""), ("1 of 875 stars", "0 of 875 stars"), ("2.9 times less light", "9.2 times less light"), ("still normal (K 15.3)", "still normal (K 15.9)"), ("claim_type: measurement", "claim_type: new discovery"), ("17.85-17.95", "17.58-17.95"), ("There is no spectrum.", ""), ("dec_deg: 30.64413", "dec_deg: 30.64431")]
caught = 0
for a, b in M:
    assert a in t, a
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "entry.md"; p.write_text(t.replace(a, b, 1), encoding="utf8", newline="\n"); r = subprocess.run([sys.executable, "-I", sys.argv[1], sys.argv[2], str(p)], capture_output=True, text=True, encoding="utf8"); caught += r.returncode != 0; print("caught" if r.returncode else "MISSED", repr(a[:50]), "->", repr(b[:50]))
print(caught, "of", len(M), "caught")

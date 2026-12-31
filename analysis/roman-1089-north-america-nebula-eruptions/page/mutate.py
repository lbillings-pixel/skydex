"""verify.py must fail on altered copies of the page and of the tables. usage: mutate.py <attachments> <entry.md> <scratch dir>"""
import csv, io, re, shutil, subprocess, sys
from pathlib import Path
A, E, S = map(Path, sys.argv[1:4]); page = E.read_text("utf8"); S.mkdir(parents=True, exist_ok=True)
run = lambda a, e: subprocess.run([sys.executable, "-I", "-X", "utf8", str(a / "verify.py"), str(a), str(e)], capture_output=True).returncode
assert run(A, E) == 0, "the page itself fails"
M = [("about 30 times brighter at 2.2 micron in", "about 40 times brighter at 2.2 micron in"), ("9.54 between May", "9.45 between May"), ("It does not meet the rule", "It meets the rule"), ("claim_type: candidate", "claim_type: new discovery"), ("3.72 mag since 2000", "3.27 mag since 2000"),
     ("0.44 mag in WISE", "0.74 mag in WISE"), ("we found no earlier report of the rise in K. ", ""), ("ra_deg: 314.28053", "ra_deg: 314.28153"), ("10 of them in none", "31 of them in none"), ("| September 2011 | 11.89 |", "| September 2011 | 11.98 |"), ("dust alone fits poorly but is not excluded", "dust alone is excluded"),
     ("K 16.3. A steady", "K 13.3. A steady"), ("30 faded and 7 brightened", "7 faded and 30 brightened"), ("1.67 mag brighter", "1.67 mag fainter"), ("61 per cent, 70 needed", "71 per cent, 70 needed"), ("The other 323 are in no claim.", ""), ("WISE looked only twice a year, so it can't fix such a period, and ", ""),
     ("A giant is not excluded", "A giant is excluded"), ("designed after this star was seen, ", ""), ("is Pelican IRS 17 of Bally+ 2014", "is a new star"), ("TNS, papers citing", "Papers citing")]
ok = 0
for k, (a, b) in enumerate(M):
    assert page.count(a) == 1, (page.count(a), a); f = S / f"m{k}.md"; f.write_text(page.replace(a, b), "utf8", newline="\n"); r = run(A, f); ok += r != 0; print("caught" if r else "MISSED", a[:60])
T = [("light_curve.csv", 1, "mag", "13.0"), ("spherex.csv", 1, "mag", "9.9"), ("neighbours.csv", 2, "kbright", "11.0"), ("stars.csv", 5, "dmag_image", "-0.2"), ("stars.csv", 6, "tables", "VSX"), ("review.csv", 1, "answer", "brighter"), ("review.csv", 32, "answer", "fainter"), ("light_curve.csv", 40, "mag", "9.0"), ("spherex_aperture.csv", 1, "aperture_mag", "x")]; t = 0
for k, (n, i, c, v) in enumerate(T):
    d = S / f"t{k}"; shutil.rmtree(d, ignore_errors=True); shutil.copytree(A, d); R = list(csv.DictReader(io.StringIO((d / n).read_text("utf8")))); R[i - 1][c] = v; w = csv.DictWriter(open(d / n, "w", newline="", encoding="utf8"), R[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(R); r = run(d, E); t += r != 0; print("caught" if r else "MISSED", n, i, c, v)
print(f"altered pages caught {ok} of {len(M)}, altered tables {t} of {len(T)}")

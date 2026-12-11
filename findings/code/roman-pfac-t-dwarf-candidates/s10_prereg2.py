"""S10 pre-registration check (for the page; not gating). For each unblinding log: does the PLAN.md cut before the heading
"### SPECTRA RESULT (S10)" reproduce the logged PLAN.md sha256, do the frozen scripts match pf/spec2/frozen_code/SHA256SUMS and
the logged unblinding-script hash, and do the config and every other logged input still hash as logged.
Usage (from the roman-survey folder): python -I pf/spec2/post/prereg2.py > pf/spec2/post/prereg_s10.txt"""
import hashlib, re
h = lambda b: hashlib.sha256(b).hexdigest()
plan = open("pf/PLAN.md", "rb").read()
cut = plan.index(b"\n### SPECTRA RESULT (S10)")
print(f"PLAN.md bytes 0-{cut} (cut before '\\n### SPECTRA RESULT (S10)'): sha256 {h(plan[:cut])}")
sums = dict((l.split()[1].lstrip("*"), l.split()[0]) for l in open("pf/spec2/frozen_code/SHA256SUMS", encoding="utf-8").read().splitlines() if l.strip())
bad = [f for f, s in sums.items() if h(open(f"pf/spec2/frozen_code/{f}", "rb").read()) != s]
print(f"frozen_code: {len(sums)} scripts; mismatches against SHA256SUMS {len(bad)} {bad}")
for tag in ("515", "764"):
    L = open(f"pf/spec2/t{tag}/unblind{tag}_log.txt", encoding="utf-8").read()
    print(f"unblind{tag}_log.txt sha256 {h(open(f'pf/spec2/t{tag}/unblind{tag}_log.txt', 'rb').read())}")
    u = re.search(r"pf_spec_unblind2\.py sha256 ([0-9a-f]{64})", L).group(1)
    print(f"  unblinding script logged {u[:16]}...; frozen copy match: {u == sums['pf_spec_unblind2.py']}")
    c = re.search(r"^config (\S+) ([0-9a-f]{64})", L, re.M)
    print(f"  config {c.group(1)} match: {h(open(c.group(1), 'rb').read()) == c.group(2)}")
    n = mm = 0
    for f, s in re.findall(r"^input (\S+) ([0-9a-f]{64})", L, re.M):
        b = plan[:cut] if f == "pf/PLAN.md" else open(f.replace("\\", "/"), "rb").read()
        n += 1; mm += h(b) != s
        if f == "pf/PLAN.md": print(f"  PLAN.md logged {s[:16]}...; cut reproduces it: {h(b) == s}")
    print(f"  logged inputs {n}; mismatches {mm}")

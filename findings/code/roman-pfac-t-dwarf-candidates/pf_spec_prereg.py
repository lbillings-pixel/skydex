"""Proof that the prism-spectrum rules predate 41y66_311's result: (1) pf/PLAN.md cut just before the "### SPECTRA RESULT"
heading hashes to the PLAN.md sha256 that tools/pf_spec_unblind.py logged at unblinding time; (2) every script listed in
pf/spec311/frozen_code/SHA256SUMS still matches its frozen copy and the copy in tools/; (3) the unblinding log's own
sha256.
Hashes are of the exact bytes (PLAN.md and several scripts mix CRLF and LF line endings). A checkout that converts line
endings (git core.autocrlf) changes them: use the raw files as stored in the Skydex repository.
Usage: python -I pf_spec_prereg.py > pf/spec311/prereg.txt"""
import hashlib, os, re


def rd(f):
    return open(f, "rb").read()


sha = lambda b: hashlib.sha256(b).hexdigest()
log = rd("pf/spec311/unblind_log.txt")
logged = re.search(rb"input pf/PLAN\.md ([0-9a-f]{64})", log).group(1).decode()
plan = rd("pf/PLAN.md")
cut = plan.index(b"\n### SPECTRA RESULT")
print(f"PLAN.md sha256 logged at unblinding: {logged}")
print(f"PLAN.md bytes 0-{cut} (everything before the SPECTRA RESULT heading): {sha(plan[:cut])}")
print(f"match: {sha(plan[:cut]) == logged}; PLAN.md now {len(plan)} bytes, {len(plan) - cut} bytes appended after unblinding")
n = bad = 0
for line in rd("pf/spec311/frozen_code/SHA256SUMS").decode().splitlines():
    h, f = line.split(); f = f.lstrip("*"); n += 1
    a = sha(rd(os.path.join("pf/spec311/frozen_code", f))); b = sha(rd(os.path.join("tools", f)))
    bad += not (a == h == b)
    print(f"  {f} {h} frozen {'ok' if a == h else 'DIFFERS'} tools {'ok' if b == h else 'DIFFERS'}")
print(f"frozen scripts: {n}, mismatches {bad}")
print(f"unblind_log.txt sha256 {sha(log)}")

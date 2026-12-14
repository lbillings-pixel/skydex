"""Audit 2026-12-14: put the absolute F129 magnitudes of the templates on the AB system.

tools/pf_templates.py set M_F129 = M_J(Dupuy & Liu 2012, MKO J, Vega system) + (F129 - MKO J), with the colour computed
as AB - AB. The result was therefore on the Vega zero point of MKO J while every apparent F129 is AB, so each M_F129
was too bright by the AB - Vega offset of MKO J and each photometric distance too large by 10**(offset/5).

AB_MINUS_VEGA_MKO_J = 0.938 mag is the value we take for the MKO J band from Hewett et al. 2006 (MNRAS 367, 454).
No Vega spectrum is kept with this analysis, so the constant is quoted and not recomputed here. Cross-check: with it,
41y66_311 (photometric type T6) moves from 213 to 139 pc; M. Horava's independent table gives 135 pc for type T6.

Writes a copy of the template table with M_F129 on AB (the colours are unchanged) and prints the distance factor.
Usage: python -I ab_fix.py <templates.csv> <templates_ab.csv>
"""
import csv
import sys

AB_MINUS_VEGA_MKO_J = 0.938

rows = list(csv.DictReader(open(sys.argv[1], encoding="utf-8")))
for r in rows:
    r["M_F129_vega_zero_point"] = r["M_F129"]
    r["M_F129"] = "nan" if r["M_F129"] == "nan" else f"{float(r['M_F129']) + AB_MINUS_VEGA_MKO_J:.3f}"
with open(sys.argv[2], "w", newline="", encoding="utf-8") as fo:
    w = csv.DictWriter(fo, list(rows[0].keys()), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"AB - Vega (MKO J) = {AB_MINUS_VEGA_MKO_J}; distance factor = {10 ** (-AB_MINUS_VEGA_MKO_J / 5):.4f}")

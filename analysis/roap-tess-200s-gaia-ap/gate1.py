"""Gate 1: published frequency recovered at 200 s? usage: gate1.py <controls_search.json> <controls_freq.json>"""
import json, math, sys
R = {str(r["tic"]): r for r in json.load(open(sys.argv[1]))}; P = json.load(open(sys.argv[2])); n = k = rec = 0
for t, r in R.items():
    if not r["n"]:
        print(t, "no usable data"); continue
    f, a = P[t]; seen = f if f < 216 else 432 - f; smear = abs(math.sin(math.pi * f * 200 / 86400) / (math.pi * f * 200 / 86400)); exp = a * smear
    hit = [p for p in r["peaks"] if abs(p["f"] - seen) <= 0.1]; strong = exp > 5 * r["noise_ppm"]; n += 1; k += strong; rec += strong and bool(hit)
    print(f"{t:>10} sectors {r['n']} f {f:.2f} seen {seen:.2f} expected {exp:.0f} ppm noise {r['noise_ppm']} {'testable' if strong else 'too faint'} {'RECOVERED' if hit else 'missed; peaks ' + str([(p['f'], p['amp_ppm']) for p in r['peaks'][:4]])}")
print(f"controls with data {n}, testable {k}, recovered {rec}, fraction {rec / max(k, 1):.2f}")

"""Joint orbits of the accepted targets (final.py): elements with the fit's own 68 per cent ranges, distance, agreement with the Roman positions, scores of both seasons at the joint orbit against those that were accepted. usage: orbits.py <results dir>"""
import json, sys
from pathlib import Path
R = Path(sys.argv[1])
for z in json.load(open(R / "verdicts.json")):
    if not z["accepted"]: continue
    F = json.load(open(R / f"{z['id']}_final.json")); E = F["elements"]; L = z["link"]
    print(z["id"], f"r {F['r_au']:.2f} au", " ".join(f"{k} {E[k]['value']:.3f} [{E[k]['lo68']:.3f}, {E[k]['hi68']:.3f}]" for k in ("a", "e", "i", "q")), f"| Roman {F['roman_sigma']:.2f} sigma | 2025 {F['s2025']['score']:.2f} (accepted with {L['s25']:.2f}), 2024 {F['s2024']['score']:.2f} ({L['s24']:.2f}) | nights {F['s2025']['positive']}/{F['s2025']['nights']} {F['s2024']['positive']}/{F['s2024']['nights']} | positions {len(F['positions'])}", "| limits", "both" if z["verdict"]["shifts15"] == "linked" else "A17 only")

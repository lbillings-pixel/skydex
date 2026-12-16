"""Prior-claim check, part 3 (VizieR, CfA mirror): rows within 15 arcsec (J2000 position) in M-dwarf multiplicity
catalogues, for the full-check stars. Writes lit/vizier/<cat>__<source_id>.tsv and lit/vizier_hits.csv."""
import os, sys, time, urllib.parse, urllib.request
import numpy as np, pandas as pd
CATS = {"J/AJ/160/215": "Vrijmoet+2020 RECONS perturbations", "J/AJ/157/216": "Winters+2019 25pc multiplicity",
        "J/AJ/163/178": "Vrijmoet+2022 SOAR speckle", "J/AJ/167/56": "Clark+2024 POKEMON II",
        "J/AJ/167/174": "Clark+2024 POKEMON III", "J/ApJS/271/55": "Kirkpatrick+2024 20pc census",
        "J/A+A/693/A228": "Cifuentes+2025 CARMENES multiplicity", "J/AJ/159/139": "Lamman+2020 Robo-AO",
        "J/ApJS/254/42": "Brandt 2021 HGCA"}
U = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
s = pd.read_csv("lit/dr3_status.csv", dtype={"source_id": "int64"})
s = s[s.cls.isin(["clean", "unconstrained_fit"])]
os.makedirs("lit/vizier", exist_ok=True)
hits = []
for r in s.itertuples():
    dt = 2000.0 - r.ref_epoch; pm = np.nan_to_num([r.pmra4, r.pmdec4])
    ra = r.ra4 + dt * pm[0] / 3.6e6 / np.cos(np.radians(r.dec4)); de = r.dec4 + dt * pm[1] / 3.6e6
    for cat, lab in CATS.items():
        url = U + urllib.parse.urlencode({"-source": cat, "-c": f"{ra:.6f} {de:+.6f}", "-c.rs": "15", "-out.all": "",
                                          "-out.max": "50", "-oc.form": "d"})
        txt = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "skydex-analysis"}), timeout=120).read().decode()
        rows = [l for l in txt.splitlines() if l and not l.startswith("#")]
        # data rows follow the '----' separator line(s) of each table
        n = 0; on = False
        for l in rows:
            if set(l.replace("\t", "")) <= {"-"}: on = True; continue
            if on and not l.startswith("_r") and l.strip(): n += 1
        if n:
            open(f"lit/vizier/{cat.replace('/', '_')}__{r.source_id}.tsv", "w", encoding="utf8").write(txt)
        hits.append(dict(source_id=r.source_id, name=r.name, cat=cat, label=lab, n_rows=n))
        time.sleep(0.3)
h = pd.DataFrame(hits); h.to_csv("lit/vizier_hits.csv", index=False)
print(h[h.n_rows > 0].groupby("name").label.apply(lambda x: "; ".join(x)).to_string())

"""Prior-claim check, part 4: arXiv API (abstract/title phrase search) for the full-check stars' names and aliases."""
import time, urllib.parse, urllib.request, re
import pandas as pd
NAMES = {"G 205-47": ["G 205-47", "GJ 4089"], "G 250-34": ["G 250-34", "GJ 3425", "HIP 34392"],
         "[MFL2000] J210104.18+030705.1": ["USN 2101+0307", "2MASS J21010483+0307047"], "LP 716-10": ["LP 716-10"],
         "RX J0448.7+1003": ["RX J0448.7+1003", "LEP 0448+1003"], "LP 848-50": ["LP 848-50"], "LP 440-17": ["LP 440-17", "LHS 2909"],
         "StM 193": ["StM 193", "UPM J1402+2102"], "G 154-43": ["G 154-43"], "LSR J1809-0219": ["LSR J1809-0219", "LSR 1809-0219"],
         "LP 443-17": ["LP 443-17", "LSPM J1534+1800"], "V* V1274 Her": ["V1274 Her", "LSPM J1733+1655"],
         "BD+25 3173": ["GJ 649", "BD+25 3173"], "LSPM J1925+0938": ["LSPM J1925+0938", "2MASS J19253089+0938235"],
         "L 106-15": ["L 106-15", "NLTT 36064"], "LEHPM 4771": ["LEHPM 4771", "LEHPM 1-4771"], "LEHPM 3115": ["LEHPM 3115", "LEHPM 1-3115"]}
rows = []
for star, al in NAMES.items():
    for a in al:
        qs = f'abs:"{a}" OR ti:"{a}"'
        url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": qs, "max_results": 50})
        x = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "skydex-analysis"}), timeout=120).read().decode()
        for e in re.findall(r"<entry>(.*?)</entry>", x, re.S):
            rows.append(dict(star=star, alias=a, id=re.search(r"<id>(.*?)</id>", e).group(1),
                             title=re.sub(r"\s+", " ", re.search(r"<title>(.*?)</title>", e, re.S).group(1)),
                             published=re.search(r"<published>(.*?)</published>", e).group(1)[:10]))
        time.sleep(3.1)
d = pd.DataFrame(rows).drop_duplicates(["star", "id"]); d.to_csv("lit/arxiv_hits.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(d[["star", "published", "id", "title"]].to_string())

"""Fetch InterPro Pfam entry metadata (clan = set_info) for every Pfam family found in the constructs. Public API, cached."""
import sys, time, urllib.request, urllib.error, pathlib, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import RAW, PROCESSED
FAM = RAW / "families"; T = pd.read_csv(PROCESSED / "domain_labels.csv").fillna("")
accs = sorted({x.split(":")[0] for v in T.pfam_in_construct for x in v.split(";") if x}); n = 0
for a in accs:
    f = FAM / f"pfam_{a}.json"
    if f.exists(): continue
    assert a.startswith("PF") and a[2:].isdigit()
    try: body = urllib.request.urlopen(urllib.request.Request(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{a}", headers={"Accept": "application/json", "User-Agent": "domainexpanse-research/0.1"}), timeout=60).read().decode()
    except urllib.error.HTTPError as e: body = ""; print(a, "HTTP", e.code)
    f.write_text(body); n += 1; time.sleep(0.25)
print("unique Pfam families:", len(accs), "| fetched now:", n)

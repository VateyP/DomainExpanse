"""Day 3: fetch family/fold annotation for the 64 domains from public EBI/UniProt APIs and cache the raw JSON.
Sources: UniProt REST (entry name -> accession), PDBe SIFTS (construct range), InterPro (Pfam), PDBe mappings (CATH, SCOP)."""
import json, re, sys, time, urllib.request, urllib.error, urllib.parse
import pandas as pd
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import RAW, PROCESSED
OUT = RAW / "families"; OUT.mkdir(exist_ok=True)
S = pd.read_csv(PROCESSED / "mapping_summary.csv"); log = []
def get(url, name):
    f = OUT / name
    if f.exists(): return f.read_text(), "cached"
    for attempt in range(3):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "domainexpanse-research/0.1"}), timeout=60)
            body = r.read().decode(); code = r.status; break
        except urllib.error.HTTPError as e: body, code = "", e.code; break
        except Exception as e: body, code = "", f"ERR {type(e).__name__}"; time.sleep(2)
    f.write_text(body); log.append((name, url, code)); time.sleep(0.25); return body, code
for r in S.itertuples():
    assert re.fullmatch(r"[A-Z0-9]+_[A-Z0-9]+", r.uniprot) and re.fullmatch(r"[0-9][a-z0-9]{3}", r.pdb.lower())
    pdb = r.pdb.lower()
    body, _ = get(f"https://rest.uniprot.org/uniprotkb/search?query=id:{r.uniprot}&fields=accession,id,length&format=tsv", f"uniprot_{r.uniprot}.tsv")
    rows = [l.split("\t") for l in body.strip().splitlines()[1:]]
    get(f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb}", f"sifts_{pdb}.json")
    get(f"https://www.ebi.ac.uk/pdbe/api/mappings/cath/{pdb}", f"cath_{pdb}.json")
    get(f"https://www.ebi.ac.uk/pdbe/api/mappings/scop/{pdb}", f"scop_{pdb}.json")
    for acc, *_ in rows[:1]:
        get(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{acc}?page_size=200", f"interpro_{acc}.json")
L = pd.DataFrame(log, columns=["file", "url", "status"]); L.to_csv(PROCESSED / "families_fetch_log.csv", index=False)
print("new requests:", len(L), "| status counts:", L.status.astype(str).value_counts().to_dict())
print(L[~L.status.astype(str).isin(["200"])].assign(kind=lambda d: d.file.str.split("_").str[0]).groupby(["kind", "status"]).size())

"""Day 2: download the PDB entry named at the end of each Tsuboyama assay from RCSB (wwPDB, freely usable; cite the PDB IDs)."""
import re, sys, time, urllib.request, urllib.error
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import RAW, PROCESSED
import pandas as pd
OUT = RAW / "structures"; OUT.mkdir(exist_ok=True)
inv = pd.read_csv(PROCESSED / "inventory.csv"); log = []
for pdb in inv.pdb:
    assert re.fullmatch(r"[0-9][A-Za-z0-9]{3}", pdb), pdb
    for ext in ("pdb", "cif"):
        dest = OUT / f"{pdb}.{ext}"
        if dest.exists(): log.append((pdb, ext, "cached", dest.stat().st_size)); break
        try:
            data = urllib.request.urlopen(f"https://files.rcsb.org/download/{pdb}.{ext}", timeout=60).read()
        except urllib.error.HTTPError as e:
            log.append((pdb, ext, f"HTTP {e.code}", 0)); continue
        dest.write_bytes(data); log.append((pdb, ext, "ok", len(data))); time.sleep(0.2); break
L = pd.DataFrame(log, columns=["pdb", "fmt", "status", "bytes"]); L.to_csv(PROCESSED / "structure_fetch_log.csv", index=False)
print(L.status.value_counts().to_dict(), "| total MB", round(L[L.status.isin(["ok","cached"])].bytes.sum()/1e6, 1))
print(L[L.status.str.startswith("HTTP")].to_string(index=False))
print("final format per entry:", L[L.status.isin(["ok","cached"])].fmt.value_counts().to_dict(), "| entries obtained:", L[L.status.isin(["ok","cached"])].pdb.nunique(), "of", inv.pdb.nunique())

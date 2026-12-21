"""Day 1: inventory the Tsuboyama_2023 assays, classify mutants, write tables."""
import re, sys
import pandas as pd
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from config import PROCESSED, EXPECTED_N_ASSAYS
from load import assay_files, load_assay, classify

files = assay_files()
assert len(files) == EXPECTED_N_ASSAYS, len(files)
rows, allv = [], []
for p in files:
    df = load_assay(p)
    df["kind"] = df["mutant"].map(classify)
    allv.append(df)
    wt = df["mutated_sequence"].iloc[0]
    rows.append(dict(
        DMS_filename=p.name, domain=p.stem.replace("_Tsuboyama_2023_", "|").split("|")[0],
        pdb=p.stem.split("_")[-1], n_rows=len(df),
        n_single=(df.kind == "single").sum(), n_multiple=(df.kind == "multiple").sum(),
        n_other=(df.kind == "other").sum(), seq_len=len(wt),
        n_nan_score=df.DMS_score.isna().sum(),
        n_dup_single=df[df.kind == "single"].mutant.duplicated().sum()))
inv = pd.DataFrame(rows)
inv.to_csv(PROCESSED / "inventory.csv", index=False)
V = pd.concat(allv, ignore_index=True)
V[V.kind == "single"].to_csv(PROCESSED / "single_substitutions.csv.gz", index=False)
pd.set_option("display.width", 200, "display.max_rows", 100)
print(inv.drop(columns="DMS_filename").to_string())
print("\nTOTAL rows", len(V), "| single", (V.kind=="single").sum(), "| multiple", (V.kind=="multiple").sum(), "| other", (V.kind=="other").sum())
print("other examples:", V[V.kind=="other"].mutant.head(10).tolist())
print("NaN scores:", V.DMS_score.isna().sum(), "| dup single:", inv.n_dup_single.sum())
print(V[V.kind=="single"].DMS_score.describe())

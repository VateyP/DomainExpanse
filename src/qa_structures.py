"""Day 2 QA: is the position map non-trivial, what experiment is each structure, and which domains pass?"""
import re, sys, numpy as np, pandas as pd
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import RAW, PROCESSED
M = pd.read_csv(PROCESSED / "position_maps.csv"); S = pd.read_csv(PROCESSED / "mapping_summary.csv")
M["offset"] = M.pdb_resseq - M.target_pos
g = M.groupby("DMS_filename")
S["offset_first"] = g.offset.first().reindex(S.DMS_filename).values
S["n_distinct_offsets"] = g.offset.nunique().reindex(S.DMS_filename).values
S["has_icode"] = g.pdb_icode.apply(lambda x: (x.fillna("") != "").any()).reindex(S.DMS_filename).values
def meta(pdb):
    t = open(RAW / "structures" / f"{pdb}.pdb").read(); h = t[:200000]
    expdta = re.search(r"^EXPDTA\s+(.+)$", h, re.M).group(1).strip()
    res = re.search(r"REMARK   2 RESOLUTION\.\s+([\d.]+)", h)
    return expdta, float(res.group(1)) if res else np.nan, len(re.findall(r"^MODEL ", t, re.M))
S[["expdta", "resolution", "n_models"]] = [meta(p) for p in S.pdb]
S["method"] = np.where(S.expdta.str.contains("NMR"), "NMR", np.where(S.expdta.str.contains("X-RAY"), "X-ray", S.expdta))
print("offset 0 (PDB numbering == target numbering):", int((S.n_distinct_offsets == 1).where(S.offset_first == 0).sum()), "| constant non-zero offset:", int(((S.n_distinct_offsets == 1) & (S.offset_first != 0)).sum()), "| varying offset (gaps/insertions):", int((S.n_distinct_offsets > 1).sum()), "| with insertion codes:", int(S.has_icode.sum()))
print("offsets seen:", sorted(S.offset_first.dropna().astype(int).unique())[:20], "...")
print("methods:", S.method.value_counts().to_dict(), "| X-ray resolution range:", S.resolution.min(), "-", S.resolution.max(), "| NMR models per entry min/median/max:", S[S.method=='NMR'].n_models.min(), S[S.method=='NMR'].n_models.median(), S[S.method=='NMR'].n_models.max())
S["pass_qa"] = (S.n_mismatch <= 2) & (S.n_unmapped == 0)
print("PASS QA (<=2 mismatches and no unmapped positions):", int(S.pass_qa.sum()), "of 64 | mismatches total:", int(S.n_mismatch.sum()), "| unmapped total:", int(S.n_unmapped.sum()))
print("domains with no HELIX records:", int((S.n_helix_records == 0).sum()), "->", S[S.n_helix_records == 0].uniprot.tolist())
print("RSA missing:", int(M.rsa.isna().sum()), "of", len(M), "| RSA range", round(M.rsa.min(), 3), round(M.rsa.max(), 3), "| share >1:", round((M.rsa > 1).mean(), 4))
S.to_csv(PROCESSED / "mapping_summary.csv", index=False)
print(S[S.n_distinct_offsets > 1][["uniprot", "pdb", "offset_first", "n_distinct_offsets"]].head(10).to_string(index=False))

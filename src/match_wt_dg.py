"""Match the 64 ProteinGym Tsuboyama domains to Zenodo Single_DMS_list.csv by wild-type sequence; compare wt dG with the score floor."""
import sys, pandas as pd, numpy as np
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import RAW, PROCESSED
L = pd.read_csv(RAW / "zenodo_7992926" / "Single_DMS_list.csv")
ref = pd.read_csv(RAW / "DMS_substitutions.csv"); ref = ref[ref.DMS_filename.str.contains("Tsuboyama_2023")]
V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz")
mn = V.groupby("DMS_filename").DMS_score.min(); mx = V.groupby("DMS_filename").DMS_score.max()
print("list rows", len(L), "| unique aa_seq", L.aa_seq.nunique(), "| DMS_group values", L.DMS_group.value_counts().to_dict())
rows, miss = [], []
for r in ref.itertuples():
    h = L[L.aa_seq == r.target_seq]
    if len(h) == 0: miss.append(r.DMS_id); continue
    rows.append(dict(DMS_filename=r.DMS_filename, dom=r.UniProt_ID, n_hits=len(h), name=";".join(h.name.astype(str).head(2)),
        wt_dg_med=h.wt_dg_med.iloc[0], wt_dg_max=h.wt_dg_max.iloc[0], wt_dg_std_max=h.wt_dg_std_max.iloc[0], min_score=mn[r.DMS_filename], max_score=mx[r.DMS_filename]))
d = pd.DataFrame(rows)
print("exact-sequence matches:", len(d), "of 64 | unmatched:", miss)
if len(d):
    d["floor_implied_min"] = -1 - d.wt_dg_med; d["ceil_implied_max"] = 5 - d.wt_dg_med
    print(d[["wt_dg_med","wt_dg_max","min_score","max_score","floor_implied_min","ceil_implied_max"]].describe().loc[["min","50%","max"]].round(2).to_string())
    print("domains with min_score < implied floor-0.25 (below -1 dG):", int((d.min_score < d.floor_implied_min - 0.25).sum()))
    print("domains with max_score > implied ceiling:", int((d.max_score > d.ceil_implied_max).sum()))
    print("Spearman(wt_dg_med, min_score) =", round(d.wt_dg_med.corr(d.min_score, method="spearman"), 3), "| expected strongly negative if min_score ~ -1 - wt_dg")
    d.to_csv(PROCESSED / "wt_dg_by_domain.csv", index=False)

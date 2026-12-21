"""Side-by-side comparison of the Day 4 baseline results on the old 64-domain splits (archived, superseded/day4_results/), on the first development set (archived, superseded/first_draw/) and on the current development set (results/).
Inputs: superseded/day4_results/baselines_metrics.csv, baselines_leakage_gap.csv and results/baselines_metrics.csv, baselines_leakage_gap.csv. Outputs: results/baselines_old_vs_new.csv, results/baselines_gap_old_vs_new.csv and a printed table (log: results/logs/compare_baselines.txt).
Reads no sealed file. Describes the two evaluations; the old numbers were computed on all 64 domains, the new ones on the development domains only, so differences mix a different data subset and new folds."""
import sys, pathlib
import pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
import no_sealed; no_sealed.install()

def main():
    old = pd.read_csv(ROOT / "superseded" / "day4_results" / "baselines_metrics.csv"); new = pd.read_csv(RESULTS / "baselines_metrics.csv")
    first = pd.read_csv(ROOT / "superseded" / "first_draw" / "baselines_metrics.csv")          # first development set (archived by archive_first_draw.py)
    k = ["regime", "method", "subset"]; cols = ["domains", "rho_mean", "rho_sd", "recall_mean", "recall_sd"]
    M = old[k + cols].rename(columns={c: f"{c}_old" for c in cols}).merge(first[k + cols].rename(columns={c: f"{c}_dev1" for c in cols}), on=k, how="outer", validate="1:1") \
        .merge(new[k + cols].rename(columns={c: f"{c}_new" for c in cols}), on=k, how="outer", validate="1:1")
    keep = k + [f"{c}_{s}" for c in cols for s in ["old", "dev1", "new"]]; M[keep].to_csv(RESULTS / "baselines_old_vs_new.csv", index=False)
    g = lambda d, s: pd.read_csv(d / "baselines_leakage_gap.csv").add_suffix(f"_{s}").rename(columns={f"method_{s}": "method", f"subset_{s}": "subset"})
    G = g(ROOT / "superseded" / "day4_results", "old").merge(g(ROOT / "superseded" / "first_draw", "dev1"), on=["method", "subset"]).merge(g(RESULTS, "new"), on=["method", "subset"])
    G.to_csv(RESULTS / "baselines_gap_old_vs_new.csv", index=False)
    pd.set_option("display.width", 250)
    for sub in ["all", "unflagged"]:
        t = M[M.subset == sub]; print(f"\n== subset = {sub}: per-domain Spearman rho mean | top-10% recall mean: 64 domains (Day 4) -> first dev set -> current dev set")
        for r in t.itertuples(): print(f"{r.regime:10s} {r.method:36s} rho {r.rho_mean_old:+.3f} -> {r.rho_mean_dev1:+.3f} -> {r.rho_mean_new:+.3f} | recall {r.recall_mean_old:.3f} -> {r.recall_mean_dev1:.3f} -> {r.recall_mean_new:.3f} | domains {int(r.domains_old)} -> {int(r.domains_dev1)} -> {int(r.domains_new)}")
    print("\n== leakage gap (A minus C primary), mean rho: 64 domains -> first dev set -> current dev set"); print(G.round(4).to_string(index=False))

if __name__ == "__main__":
    main()

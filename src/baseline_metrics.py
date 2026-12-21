"""Day 4: per-domain Spearman rho and top-10% recall for the baselines (RANDOM, B0, B1, B2, POS_MEAN in regime A only), in every regime, on all variants and on unflagged variants.
Inputs: data/processed/dev_splits.csv (sha256-checked against the plan; the development set only; the sealed file is unreadable), single_substitutions.csv.gz, variant_flags.csv, position_maps.csv (via baselines.py).
Outputs: results/baselines_metrics.csv, results/baselines_per_domain.csv and a printed summary (log: results/logs/baseline_metrics.txt)."""
import sys, pathlib, math, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import *

def main():
    S = load(); print(f"rows {len(S):,}; domains {S.domain.nunique()}; near-limit flagged {int(S.near_limit.sum()):,}")
    perm = np.random.default_rng(TIE_SEED).permutation(len(S))      # fixed random tie-break key per row

    def per_domain(pred, mask):
        out = []
        for dom, idx in S[mask].groupby("domain").indices.items():
            sub = S[mask].iloc[idx]; y = sub.score.values; p = pred[sub.index.values]; n = len(y)
            rho = spearmanr(p, y)[0] if np.ptp(p) > 0 else np.nan
            k = math.ceil(TOPK_FRAC * n); key = perm[sub.index.values]
            top_p = set(np.lexsort((key, -p))[:k]); top_y = set(np.argsort(-y, kind="stable")[:k])      # measured ties are not an issue (all values distinct)
            out.append(dict(domain=dom, n=n, rho=rho, recall=len(top_p & top_y) / k))
        return pd.DataFrame(out)

    methods = {}; fallbacks = {}
    rows = []; dom_rows = []
    for reg, col in REGIMES.items():
        b0, fb = b0_predict(S, col); fallbacks[reg] = fb
        methods = {"RANDOM": random_predict(S), "B0 pair mean": b0, "B1 BLOSUM62": b1_predict(S), "B2 burial x dHyd": b2_predict(S)}
        if reg == "A": methods["POS_MEAN (A only; leak diagnostic)"] = posmean_predict(S, b0)
        for name, pred in methods.items():
            for subset, mask in [("all", np.ones(len(S), bool)), ("unflagged", ~S.near_limit.values)]:
                d = per_domain(pred, pd.Series(mask, index=S.index)); d["regime"] = reg; d["method"] = name; d["subset"] = subset; dom_rows.append(d)
                rows.append(dict(regime=reg, method=name, subset=subset, domains=len(d), rho_undefined=int(d.rho.isna().sum()), rho_mean=d.rho.mean(), rho_sd=d.rho.std(ddof=1), rho_median=d.rho.median(), recall_mean=d.recall.mean(), recall_sd=d.recall.std(ddof=1)))
    R = pd.DataFrame(rows); D = pd.concat(dom_rows); R.to_csv(RESULTS / "baselines_metrics.csv", index=False); D.to_csv(RESULTS / "baselines_per_domain.csv", index=False)
    pd.set_option("display.width", 250)
    print("\nB0 fallbacks (variants predicted from pair / mutant-aa / global):", fallbacks)
    for sub in ["all", "unflagged"]:
        print(f"\n== per-domain Spearman rho and top-10% recall, mean (sd across domains), subset = {sub}")
        t = R[R.subset == sub]; piv = t.assign(v=t.apply(lambda r: f"{r.rho_mean:+.3f} ({r.rho_sd:.3f}) | {r.recall_mean:.3f} ({r.recall_sd:.3f})", axis=1)).pivot(index="method", columns="regime", values="v")[list(REGIMES)]
        print(piv.fillna("-").to_string())
    print("\nundefined rho (constant predictions) counts:", R[R.rho_undefined > 0][["regime", "method", "subset", "rho_undefined"]].to_dict("records"))

if __name__ == "__main__":
    main()

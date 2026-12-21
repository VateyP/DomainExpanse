"""Day 5: evaluate M1 out-of-fold predictions: per-domain Spearman rho and top-10% recall, fold-level results, leakage gap A minus C with a domain bootstrap,
and a table beside B0, B1, B2, RANDOM and the same-position mean. Plan sections 6d and 6g. Development set only; true scores come from the dev variants via baselines.load().

What:    metric definitions are those of src/baseline_metrics.py (copied; the script first checks that it reproduces the logged B0 regime-A rho_mean to 1e-12).
         subsets: all variants and unflagged variants (near-assay-limit rule). Regimes: A, B, C primary. Reports how many domains have an undefined rho.
         Fold-level table names the C-primary fold that holds the 13-domain bundle. With --canary the predictions come from the target-shuffled run and the script
         applies the frozen pass rule (|mean per-domain rho| <= M1_CANARY_MAX_ABS_RHO in every regime); exit status 1 if it fails.
Inputs:  results/<tag>_oof_predictions.csv (train_m1.py), results/baselines_metrics.csv, results/baselines_per_domain.csv, dev_components.csv, dev_splits.csv
Outputs: results/<tag>_metrics.csv, <tag>_per_domain.csv, <tag>_folds.csv, <tag>_seed_spread.csv, <tag>_leakage_gap.csv, <tag>_vs_baselines.csv, results/logs/eval_<tag>.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/eval_m1.py --tag m1 [--canary] [--method M1]   (--method only changes the label; src/eval_m2.py calls this with M2)
"""
import argparse, math, sys, pathlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import load, b0_predict, REGIMES
import no_sealed; no_sealed.install()


def make_per_domain(S):
    perm = np.random.default_rng(TIE_SEED).permutation(len(S))               # same fixed tie-break key per row as baseline_metrics.py

    def per_domain(pred, mask):
        out = []
        for dom, idx in S[mask].groupby("domain").indices.items():
            sub = S[mask].iloc[idx]; y = sub.score.values; p = pred[sub.index.values]; n = len(y)
            rho = spearmanr(p, y)[0] if np.ptp(p) > 0 else np.nan
            k = math.ceil(TOPK_FRAC * n); key = perm[sub.index.values]
            top_p = set(np.lexsort((key, -p))[:k]); top_y = set(np.argsort(-y, kind="stable")[:k])
            out.append(dict(domain=dom, n=n, rho=rho, recall=len(top_p & top_y) / k))
        return pd.DataFrame(out)
    return per_domain


def summarise(d):
    return dict(domains=len(d), rho_undefined=int(d.rho.isna().sum()), rho_mean=d.rho.mean(), rho_sd=d.rho.std(ddof=1), rho_median=d.rho.median(), recall_mean=d.recall.mean(), recall_sd=d.recall.std(ddof=1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", required=True); ap.add_argument("--canary", action="store_true"); ap.add_argument("--method", default="M1"); a = ap.parse_args()
    S = load(); per_domain = make_per_domain(S); allm = np.ones(len(S), bool); unfl = ~S.near_limit.values
    b0, _ = b0_predict(S, "fold_A"); chk = per_domain(b0, pd.Series(allm, index=S.index)).rho.mean(); logged = pd.read_csv(RESULTS / "baselines_metrics.csv").query("regime == 'A' and method == 'B0 pair mean' and subset == 'all'").rho_mean.iloc[0]
    assert abs(chk - logged) < 1e-12, f"metric code does not reproduce the logged B0 rho ({chk} vs {logged})"; print(f"metric self-check: B0 regime A rho_mean {chk:+.12f} equals the logged value (|diff| {abs(chk - logged):.1e})")
    P = pd.read_csv(RESULTS / f"{a.tag}_oof_predictions.csv"); seed_cols = sorted(c for c in P.columns if c.startswith("pred_s"))
    big = pd.read_csv(RESULTS / "dev_components.csv").iloc[0]; big_members = big.members.split(); assert int(big.domains) == 13
    DS = pd.read_csv(DEV_SPLITS_FILE, usecols=["domain", "fold_C_primary"]).drop_duplicates("domain").set_index("domain"); big_fold = int(DS.loc[big_members[0], "fold_C_primary"]); assert (DS.loc[big_members, "fold_C_primary"] == big_fold).all()
    print(f"{a.tag}: predictions {len(P):,} rows, seeds {len(seed_cols)}; the 13-domain bundle is in C-primary fold {big_fold}")
    rows, dom_rows, fold_rows, seed_rows, preds = [], [], [], [], {}
    for reg in M1_REGIMES:
        R = P[P.regime == reg].set_index(["DMS_filename", "mutant"]).reindex(pd.MultiIndex.from_frame(S[["DMS_filename", "mutant"]])); assert R.pred.notna().all() and len(R) == len(S)
        pred = R.pred.values; preds[reg] = (pred, R["std"].values)
        for sub, mask in (("all", allm), ("unflagged", unfl)):
            d = per_domain(pred, pd.Series(mask, index=S.index)); d["regime"] = reg; d["subset"] = sub; dom_rows.append(d); rows.append(dict(regime=reg, method=a.method, subset=sub, **summarise(d)))
        for si, c in enumerate(seed_cols):
            d = per_domain(R[c].values, pd.Series(allm, index=S.index)); seed_rows.append(dict(regime=reg, seed_index=si, rho_mean=d.rho.mean(), recall_mean=d.recall.mean()))
        for f in range(N_FOLDS):                                              # fold-level: per-domain metrics on the test rows of one outer fold
            m = pd.Series((R.outer_fold.values == f), index=S.index); d = per_domain(pred, m)
            fold_rows.append(dict(regime=reg, outer_fold=f, domains=len(d), variants=int(m.sum()), rho_mean=d.rho.mean(), rho_sd=d.rho.std(ddof=1), rho_undefined=int(d.rho.isna().sum()), recall_mean=d.recall.mean(),
                                  bundle13_domains_in_fold=int(len(set(big_members) & set(S.domain[m]))), holds_13_domain_bundle=bool(reg == "C_primary" and f == big_fold)))
    Mt, D, Fo, Sd = pd.DataFrame(rows), pd.concat(dom_rows), pd.DataFrame(fold_rows), pd.DataFrame(seed_rows)
    Mt.to_csv(RESULTS / f"{a.tag}_metrics.csv", index=False); D.to_csv(RESULTS / f"{a.tag}_per_domain.csv", index=False); Fo.to_csv(RESULTS / f"{a.tag}_folds.csv", index=False)
    sp = Sd.groupby("regime").agg(seeds=("rho_mean", "size"), rho_mean_over_seeds=("rho_mean", "mean"), rho_mean_sd_over_seeds=("rho_mean", lambda x: x.std(ddof=1) if len(x) > 1 else np.nan), recall_mean_over_seeds=("recall_mean", "mean")).reset_index(); sp.to_csv(RESULTS / f"{a.tag}_seed_spread.csv", index=False)
    pd.set_option("display.width", 250)
    print(f"\n== {a.tag}: per-domain Spearman rho and top-10% recall (mean (sd across domains)), domains with undefined rho"); 
    for r in Mt.itertuples(): print(f"{r.regime:10s} {r.subset:10s} domains {r.domains} undefined {r.rho_undefined}: rho {r.rho_mean:+.3f} ({r.rho_sd:.3f}) median {r.rho_median:+.3f} | recall {r.recall_mean:.3f} ({r.recall_sd:.3f})")
    print("\nspread of the headline over model seeds (mean per-domain rho, all variants):"); print(sp.round(4).to_string(index=False))
    print(f"\nfold-level (fold {big_fold} of C primary holds the 13-domain bundle; in A and B every fold holds variants of all 13 of its domains):"); print(Fo.round(4).to_string(index=False))
    rng = np.random.default_rng(TIE_SEED); gap = []
    for sub in ("all", "unflagged"):
        a_ = D[(D.regime == "A") & (D.subset == sub)].set_index("domain").rho; c_ = D[(D.regime == "C_primary") & (D.subset == sub)].set_index("domain").rho
        diff = (a_ - c_).dropna(); bs = [diff.values[rng.integers(0, len(diff), len(diff))].mean() for _ in range(N_BOOTSTRAP)]
        gap.append(dict(method=a.method, subset=sub, domains=len(diff), gap=diff.mean(), lo=np.quantile(bs, .025), hi=np.quantile(bs, .975)))
    G = pd.DataFrame(gap); G.to_csv(RESULTS / f"{a.tag}_leakage_gap.csv", index=False); print("\nleakage gap (A minus C primary, mean per-domain rho; paired bootstrap over domains):"); print(G.round(4).to_string(index=False))
    if a.canary:
        worst = Mt[Mt.subset == "all"].rho_mean.abs().max(); ok = worst <= M1_CANARY_MAX_ABS_RHO
        print(f"\nCANARY: largest |mean per-domain rho| over regimes = {worst:.4f}; rule <= {M1_CANARY_MAX_ABS_RHO} -> {'PASS' if ok else 'FAIL: STOP'}"); sys.exit(0 if ok else 1)
    B = pd.read_csv(RESULTS / "baselines_metrics.csv"); B = B[B.regime.isin(M1_REGIMES)]; comp = pd.concat([B[["regime", "method", "subset", "domains", "rho_undefined", "rho_mean", "rho_sd", "recall_mean", "recall_sd"]], Mt[B.columns.intersection(Mt.columns).tolist()]]); comp.to_csv(RESULTS / f"{a.tag}_vs_baselines.csv", index=False)
    for sub in ("all", "unflagged"):
        t = comp[comp.subset == sub]; piv = t.assign(v=t.apply(lambda r: f"{r.rho_mean:+.3f} ({r.rho_sd:.3f}) | {r.recall_mean:.3f}", axis=1)).pivot(index="method", columns="regime", values="v")[M1_REGIMES]
        print(f"\n== beside the baselines, subset = {sub}: rho mean (sd across domains) | top-10% recall mean"); print(piv.fillna("-").to_string())


if __name__ == "__main__":
    main()

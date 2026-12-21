"""Rebuild the cross-validation regimes on the development set only (dev_set.csv; the sealed set is never read). N_FOLDS folds, SPLIT_SEED, same rules as the archived Day 3 splits:
A = KFold(shuffle) over variants; B = GroupKFold(shuffle) over (domain, position); C primary = bundles of the combined-label rule (Pfam clan or family, CATH topology) assigned largest-first to the fold with the fewest variants (seeded ties);
sensitivities C-whole (each domain a group) and C-30 (average linkage, identity over the shorter sequence >= ID_THRESHOLD_PRIMARY, recomputed on the development domains), same assignment.
Inputs: data/processed/dev_set.csv, domain_labels.csv, pairwise_identity.csv. Outputs: data/processed/dev_splits.csv, results/dev_fold_table.csv, results/dev_components.csv (log: results/logs/dev_splits.txt). Asserts no held-out group appears in training."""
import sys, hashlib, pathlib
import numpy as np, pandas as pd
from sklearn.model_selection import GroupKFold, KFold
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from split_tools import label_sets, bundles, relabel_by_weight, assign, average_linkage_clusters

def main():
    dev = pd.read_csv(DEV_SET_FILE); DL = pd.read_csv(PROCESSED / "domain_labels.csv"); P = pd.read_csv(PROCESSED / "pairwise_identity.csv")
    doms = [d for d in DL.domain if d in set(dev.domain)]; n = len(doms); L = label_sets(DL[DL.domain.isin(doms)]); wv = dev.domain.value_counts().reindex(doms).values
    print(f"development set: {len(dev):,} variants, {n} domains")
    comp = relabel_by_weight(bundles(doms, L), wv)
    old = pd.read_csv(DOMAIN_GROUPS_FILE).set_index("domain").component      # archived frozen bundles: no bundle may be split by sealing
    for c in set(comp): assert len(set(old[np.array(doms)[comp == c]])) == 1, "a frozen bundle was split"
    whole = relabel_by_weight(np.arange(n), wv); c30 = relabel_by_weight(average_linkage_clusters(doms, P, ID_THRESHOLD_PRIMARY), wv)
    fold = {"C_primary": assign(comp, wv, N_FOLDS, SPLIT_SEED), "C_whole": assign(whole, wv, N_FOLDS, SPLIT_SEED), "C_30": assign(c30, wv, N_FOLDS, SPLIT_SEED)}
    di = dev.domain.map({d: i for i, d in enumerate(doms)}).values; S = dev.copy(); X = np.arange(len(S)); fa = np.full(len(S), -1); fb = np.full(len(S), -1)
    for f, (_, te) in enumerate(KFold(N_FOLDS, shuffle=True, random_state=SPLIT_SEED).split(X)): fa[te] = f
    gB = S.domain + "|" + S.position.astype(str)
    for f, (_, te) in enumerate(GroupKFold(N_FOLDS, shuffle=True, random_state=SPLIT_SEED).split(X, groups=gB.values)): fb[te] = f
    S["fold_A"] = fa; S["fold_B"] = fb
    for tag, g in [("C_primary", comp), ("C_whole", whole), ("C_30", c30)]: S[f"group_{tag}"] = g[di]; S[f"fold_{tag}"] = fold[tag][di]
    for col in ["fold_A", "fold_B", "fold_C_primary", "fold_C_whole", "fold_C_30"]: assert S[col].between(0, N_FOLDS - 1).all(), col
    for fcol, gcol in [("fold_B", gB), ("fold_C_primary", S.group_C_primary), ("fold_C_whole", S.group_C_whole), ("fold_C_30", S.group_C_30)]:
        for f in range(N_FOLDS):
            te = S[fcol] == f; assert te.any() and not (set(gcol[te]) & set(gcol[~te])), (fcol, f)
    for f in range(N_FOLDS):
        te = {i for i in range(n) if fold["C_primary"][i] == f}
        for i in te:
            for j in range(n):
                if j not in te: assert not (L[doms[i]] & L[doms[j]]), (doms[i], doms[j])
    assert len(S) == len(dev) and not S.duplicated(["DMS_filename", "mutant"]).any()
    S.to_csv(DEV_SPLITS_FILE, index=False); h = hashlib.sha256(DEV_SPLITS_FILE.read_bytes()).hexdigest()
    rows = []
    for tag, col in [("A", "fold_A"), ("B", "fold_B"), ("C_primary", "fold_C_primary"), ("C_whole", "fold_C_whole"), ("C_30", "fold_C_30")]:
        v = S[col].value_counts().sort_index(); nd = S.groupby(col).domain.nunique().sort_index()
        for f in v.index: rows.append(dict(regime=tag, fold=int(f), domains=int(nd[f]), variants=int(v[f]), ratio_to_mean=float(v[f] / v.mean())))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "dev_fold_table.csv", index=False)
    sz = np.bincount(comp); pd.DataFrame([dict(component=int(c), domains=int(sz[c]), variants=int(wv[comp == c].sum()), share_of_dev=float(wv[comp == c].sum() / wv.sum()), fold=int(fold["C_primary"][comp == c][0]), members=" ".join(np.array(doms)[comp == c])) for c in range(len(sz))]).to_csv(RESULTS / "dev_components.csv", index=False)
    print(f"dev_splits.csv sha256 {h}\ncomponents {len(sz)} (singletons {(sz == 1).sum()}); sizes {[int(x) for x in sorted(sz, reverse=True)]}; C-30 clusters {len(set(c30))} (largest {np.bincount(c30).max()})")
    pd.set_option("display.width", 250); print("\nfold table (domains, variants, ratio to the regime's mean fold):")
    for tag, g in T.groupby("regime", sort=False): print(f"{tag:10s} | " + " | ".join(f"f{r.fold}: {r.domains} dom, {r.variants:,} var, {r.ratio_to_mean:.3f}x" for r in g.itertuples()) + f" | max/mean {g.ratio_to_mean.max():.3f}")
    print("\nprimary components of 2 or more domains:"); print(pd.read_csv(RESULTS / "dev_components.csv").query("domains > 1")[["component", "domains", "variants", "share_of_dev", "fold", "members"]].to_string(index=False))
    print("\nassertions passed: every variant assigned; no held-out (domain, position)/bundle/cluster/domain in training; no shared Pfam clan/family or CATH topology across the C-primary boundary; no frozen bundle split")

if __name__ == "__main__":
    main()

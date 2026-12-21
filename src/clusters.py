"""Day 3: cluster domains by identity threshold, diagnose chaining, preview (NOT freeze) fold sizes, plot real vs null identity."""
import sys, numpy as np, pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.model_selection import GroupKFold, KFold
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import *
P = pd.read_csv(PROCESSED / "pairwise_identity.csv"); N = pd.read_csv(RESULTS / "null_identity.csv.gz")
inv = pd.read_csv(PROCESSED / "inventory.csv"); ref = pd.read_csv(RAW / "DMS_substitutions.csv"); ref = ref[ref.DMS_filename.str.contains("Tsuboyama_2023")].reset_index(drop=True)
names = ref.UniProt_ID.tolist(); n = len(names); fn = dict(zip(ref.UniProt_ID, ref.DMS_filename)); nvar = inv.set_index("DMS_filename").n_single
def matrix(col):
    D = np.zeros((n, n)); D[P.i, P.j] = P[col]; D[P.j, P.i] = P[col]; np.fill_diagonal(D, 1.0); return D

def cluster(col, t):
    D = matrix(col); A = (D >= t) & ~np.eye(n, dtype=bool)
    k, lab = connected_components(coo_matrix(A), directed=False)
    # chaining diagnostics
    d = 1 - D; np.fill_diagonal(d, 0); avg = fcluster(linkage(squareform(d, checks=False), "average"), 1 - t, "distance")
    sizes = np.bincount(lab); big = int(np.argmax(sizes)); mem = np.where(lab == big)[0]
    sub = D[np.ix_(mem, mem)][np.triu_indices(len(mem), 1)] if len(mem) > 1 else np.array([1.0])
    return dict(col=col, t=t, k=k, labels=lab, sizes=sorted(sizes, reverse=True), n_singletons=int((sizes == 1).sum()), largest=int(sizes.max()),
        largest_dom_frac=sizes.max() / n, largest_var_frac=nvar[[fn[names[i]] for i in mem]].sum() / nvar.sum(),
        linked_pairs=int(A.sum() // 2), avg_k=len(set(avg)), avg_largest=int(np.bincount(avg).max()),
        within_min=sub.min(), within_frac_below_t=float((sub < t).mean()), members=[names[i] for i in mem])

def fold_table(groups, kind, seed=SPLIT_SEED):
    X = np.arange(len(V)); folds = np.full(len(V), -1)
    sp = KFold(N_FOLDS, shuffle=True, random_state=seed).split(X) if kind == "A" else GroupKFold(N_FOLDS, shuffle=True, random_state=seed).split(X, groups=groups)
    for f, (_, te) in enumerate(sp): folds[te] = f
    return folds
V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant"]); V["pos"] = V.mutant.str[1:-1].astype(int)
dom2uni = {v: k for k, v in fn.items()}; V["uni"] = V.DMS_filename.map(dom2uni)

runs = [("id_short", ID_THRESHOLD_STRICTER, "stricter (pre-stated)"), ("id_short", ID_THRESHOLD_PRIMARY, "PRIMARY (pre-stated)"), ("id_short", ID_THRESHOLD_LOOSER, "looser (pre-stated)"),
        ("id_aln", 0.20, "post hoc: id_aln"), ("id_aln", 0.25, "post hoc: id_aln"), ("id_aln", 0.30, "post hoc: id_aln")]
out = []
for col, t, tag in runs:
    c = cluster(col, t); out.append((tag, c))
    print(f"\n== {tag} | identity={col} >= {t:.2f} | linked pairs {c['linked_pairs']} of {len(P)}")
    print(f"clusters (single linkage): {c['k']} | singletons: {c['n_singletons']} | largest: {c['largest']} domains ({c['largest_dom_frac']:.0%} of domains, {c['largest_var_frac']:.0%} of variants)")
    print("size distribution:", c["sizes"][:12], "..." if len(c["sizes"]) > 12 else "")
    print(f"average-linkage at same cut: {c['avg_k']} clusters, largest {c['avg_largest']} | largest single-linkage cluster: min internal identity {c['within_min']:.3f}, {c['within_frac_below_t']:.0%} of its internal pairs are below the threshold")
    chain = c["largest"] >= 4 and c["within_frac_below_t"] > 0.5
    print("chaining:", "YES (more than half of the largest cluster's internal pairs are below the threshold)" if chain else "no clear chaining" if c["largest"] < 10 else "possible; see numbers above")
    if col == "id_short" and t == ID_THRESHOLD_PRIMARY: print("largest cluster members:", c["members"])
pd.DataFrame([dict(tag=tag, identity=c["col"], threshold=c["t"], clusters=c["k"], singletons=c["n_singletons"], largest=c["largest"], largest_var_frac=c["largest_var_frac"], avg_link_clusters=c["avg_k"], avg_link_largest=c["avg_largest"], within_min=c["within_min"], within_frac_below_t=c["within_frac_below_t"], sizes=" ".join(map(str, c["sizes"]))) for tag, c in out]).to_csv(RESULTS / "cluster_summary.csv", index=False)

print("\n== top 10 real pairs by identity over shorter / over alignment length")
print(P.sort_values("id_short", ascending=False).head(10)[["a", "b", "len_a", "len_b", "id_short", "id_aln"]].round(3).to_string(index=False))
print(P.sort_values("id_aln", ascending=False).head(10)[["a", "b", "len_a", "len_b", "id_short", "id_aln"]].round(3).to_string(index=False))
print("id_aln: real pairs above null max (%.3f): %d | above null 99.9th (%.3f): %d" % (N.id_aln.max(), (P.id_aln > N.id_aln.max()).sum(), N.id_aln.quantile(.999), (P.id_aln > N.id_aln.quantile(.999)).sum()))

print("\n== fold preview (NOT frozen; seed", SPLIT_SEED, "; GroupKFold(shuffle=True) run once on the full variant array)")
V["grpB"] = V.uni + "|" + V.pos.astype(str); prev = []
cfgs = [("A random variants", "A", None), ("B (domain,position)", "B", V.grpB.values)]
for tag, c in out[:3]:
    cfgs.append((f"C single-linkage {tag}", "C", V.uni.map(dict(zip(names, c["labels"]))).values))
# post hoc alternatives named in the brief (chaining remedies), added after seeing the null; NOT pre-stated
Dm = matrix("id_short"); dd = 1 - Dm; np.fill_diagonal(dd, 0)
avg30 = fcluster(linkage(squareform(dd, checks=False), "average"), 1 - ID_THRESHOLD_PRIMARY, "distance")
cfgs.append(("C post hoc: average-linkage id_short>=0.30", "C", V.uni.map(dict(zip(names, avg30))).values))
for tcut, nm in [(float(N.id_aln.quantile(.999)), "id_aln >= null 99.9th pct (%.3f)" % N.id_aln.quantile(.999)), (0.30, "id_aln >= 0.30")]:
    c2 = cluster("id_aln", tcut); print(f"\npost hoc option [{nm}]: clusters {c2['k']}, largest {c2['largest']} domains ({c2['largest_var_frac']:.0%} of variants), singletons {c2['n_singletons']}, linked pairs {c2['linked_pairs']}, chaining check: {c2['within_frac_below_t']:.0%} of the largest cluster's internal pairs below the cut")
    cfgs.append((f"C post hoc: single-linkage {nm}", "C", V.uni.map(dict(zip(names, c2["labels"]))).values))
print("\naverage-linkage id_short>=0.30: clusters", len(set(avg30)), "| sizes", sorted(np.bincount(avg30)[1:], reverse=True)[:10])
for lab, kind, g in cfgs:
    if kind == "C" and len(set(g)) < N_FOLDS:
        print(f"\n{lab}: IMPOSSIBLE, only {len(set(g))} group(s) for {N_FOLDS} folds"); prev.append(dict(regime=lab, fold=-1, variants=-1, domains=-1)); continue
    f = fold_table(g, kind); V["fold"] = f
    cnt = V.groupby("fold").agg(variants=("mutant", "size"), domains=("uni", "nunique"))
    if g is not None: cnt["groups"] = pd.Series(g).groupby(f).nunique()
    print(f"\n{lab}: variants per fold {cnt.variants.tolist()} (min {cnt.variants.min()}, max {cnt.variants.max()}, max/mean {cnt.variants.max()/cnt.variants.mean():.2f}) | domains per fold {cnt.domains.tolist()}" + (f" | groups per fold {cnt.groups.tolist()}" if 'groups' in cnt else ""))
    for r in cnt.reset_index().itertuples(): prev.append(dict(regime=lab, fold=r.fold, variants=r.variants, domains=r.domains))
pd.DataFrame(prev).to_csv(RESULTS / "fold_preview.csv", index=False)

fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=False)
for a, col, title, ts in [(ax[0], "id_short", "Identity over the shorter sequence (pre-stated primary)", (ID_THRESHOLD_STRICTER, ID_THRESHOLD_PRIMARY, ID_THRESHOLD_LOOSER)), (ax[1], "id_aln", "Identity over alignment length (secondary)", (0.20, 0.25, 0.30))]:
    bins = np.linspace(0.05, 0.5, 46)
    a.hist(N[col], bins, density=True, histtype="stepfilled", color="#E69F00", alpha=.45, label=f"null: shuffled pairs (n={len(N):,})")
    a.hist(P[col], bins, density=True, histtype="step", color="#0072B2", lw=2, label=f"real domain pairs (n={len(P):,})")
    for t in ts: a.axvline(t, color="#444", ls=":", lw=1); a.text(t, a.get_ylim()[1]*.95, f"{t:.2f}", ha="right", va="top", fontsize=8, rotation=90)
    a.axvline(N[col].quantile(.999), color="#D55E00", lw=1.2); a.set_title(title, fontsize=10); a.set_xlabel("pairwise identity"); a.set_ylabel("density")
ax[0].legend(fontsize=8, loc="upper left"); fig.text(.5, -.02, "Orange line = 99.9th percentile of the null. Dotted = clustering thresholds.", ha="center", fontsize=8)
fig.tight_layout(); fig.savefig(RESULTS / "figures" / "identity_vs_null.png", dpi=150, bbox_inches="tight")

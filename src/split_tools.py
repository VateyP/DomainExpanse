"""Library (no command line): split logic shared by seal_heldout.py and dev_splits.py, ported unchanged in rule from the archived Day 3 splits.py.
Functions: label sets per domain (Pfam clan, else family; CATH topology), bundles = connected components of the label graph, largest-first greedy balanced fold assignment with seeded ties, average-linkage 30% clusters.
Inputs (via arguments): data/processed/domain_labels.csv and pairwise_identity.csv are read by the callers' helpers below. Outputs: arrays only."""
import numpy as np, pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

def split_semicolon(c): return [x for x in str(c).split(";") if x]

def label_sets(labels_df):
    """domain -> set of labels: Pfam clan id (the family id when the family has no clan) plus 'CATH:'+topology (the frozen combined-label rule)."""
    L = {}
    for _, r in labels_df.fillna("").iterrows():
        pf = {x.split(":")[0] for x in split_semicolon(r.pfam_clan)}; ca = {"CATH:" + x for x in split_semicolon(r.cath_topology_T)}
        L[r.domain] = pf | ca
    return L

def bundles(domains, L):
    """Connected components of the graph that joins two domains sharing any label. Returns an int array aligned with `domains`, ids ordered by (first member index)."""
    n = len(domains); A = np.zeros((n, n), bool)
    for i in range(n):
        for j in range(i + 1, n):
            if L[domains[i]] & L[domains[j]]: A[i, j] = A[j, i] = True
    _, comp = connected_components(coo_matrix(A), directed=False)
    first = {}
    for i, c in enumerate(comp): first.setdefault(c, i)
    order = sorted(first, key=first.get); return np.array([order.index(c) for c in comp])

def relabel_by_weight(group, weights):
    """Renumber groups: heaviest first (ties by first member index)."""
    ids = sorted(set(group), key=lambda k: (-weights[group == k].sum(), int(np.where(group == k)[0][0]))); return np.array([ids.index(k) for k in group])

def assign(group, weights, n_folds, seed):
    """Greedy balanced assignment: groups sorted by weight (largest first, ties by a seeded random key); each goes to the fold with the fewest variants so far (ties by the same generator). Returns the fold per element."""
    rng = np.random.default_rng(seed); ng = int(group.max()) + 1
    size = np.array([weights[group == g].sum() for g in range(ng)]); key = rng.permutation(ng)
    order = sorted(range(ng), key=lambda g: (-size[g], key[g])); load = np.zeros(n_folds, int); fold_of = np.zeros(ng, int)
    for g in order:
        cand = np.where(load == load.min())[0]; f = int(rng.choice(cand)) if len(cand) > 1 else int(cand[0]); fold_of[g] = f; load[f] += size[g]
    return fold_of[group]

def average_linkage_clusters(domains, P, threshold):
    """Average-linkage clusters on identity over the shorter sequence >= threshold, using only the given domains. P is pairwise_identity.csv (columns a, b, id_short)."""
    idx = {d: i for i, d in enumerate(domains)}; n = len(domains); D = np.eye(n)
    for r in P.itertuples():
        if r.a in idx and r.b in idx: D[idx[r.a], idx[r.b]] = D[idx[r.b], idx[r.a]] = r.id_short
    d = 1 - D; np.fill_diagonal(d, 0)
    return fcluster(linkage(squareform(d, checks=False), "average"), 1 - threshold, "distance")

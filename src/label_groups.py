"""Day 3: group domains by shared Pfam family / Pfam clan / CATH topology / CATH homologous superfamily / SCOP fold.
Sensitivity analysis only; none of these is the primary grouping. Compares label-sharing pairs with sequence identity."""
import sys, itertools, collections, pathlib
import numpy as np, pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.model_selection import GroupKFold
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
T = pd.read_csv(PROCESSED / "domain_labels.csv").fillna(""); P = pd.read_csv(PROCESSED / "pairwise_identity.csv"); Nn = pd.read_csv(RESULTS / "null_identity.csv.gz")
inv = pd.read_csv(PROCESSED / "inventory.csv"); nvar = dict(zip(T.DMS_filename, inv.set_index("DMS_filename").n_single[T.DMS_filename]))
names = T.domain.tolist(); n = len(names); wv = np.array([nvar[f] for f in T.DMS_filename]); NULL999 = float(Nn.id_aln.quantile(.999))
def split(c): return [x for x in c.split(";") if x]
schemes = {
 "Pfam family": [split(v) and [x.split(":")[0] for x in split(v)] for v in T.pfam_in_construct],
 "Pfam clan (clan, else family)": [[x.split(":")[0] if not x.endswith("(no clan)") else x.split(":")[0] for x in split(v)] for v in T.pfam_clan],
 "CATH topology (C.A.T)": [split(v) for v in T.cath_topology_T],
 "CATH homologous superfamily (C.A.T.H)": [sorted({".".join(c.split(".")[:4]) for c in split(v)}) for v in T.cath_codes],
 "SCOP fold": [[x.split(":")[0] for x in split(v)] for v in T.scop_fold],
}
def pair_set(lab): return {tuple(sorted(p)) for l in set(x for ls in lab for x in ls) for p in itertools.combinations([i for i, ls in enumerate(lab) if l in ls], 2)}
def components(lab):
    A = np.zeros((n, n), bool)
    for l in set(x for ls in lab for x in ls):
        mem = [i for i, ls in enumerate(lab) if l in ls]
        for a, b in itertools.combinations(mem, 2): A[a, b] = A[b, a] = True
    return connected_components(coo_matrix(A), directed=False)[1]
res = []; comp_labels = {}; SG = []
print(f"Sources/date: fetched 2026-12-12 from UniProt REST, PDBe API (SIFTS, CATH, SCOP), InterPro API (Pfam, clan set_info); min overlap with construct {MIN_OVERLAP_RESIDUES} residues\n")
for sch, lab in schemes.items():
    lab = [sorted(set(x)) for x in lab]; unl = [names[i] for i, ls in enumerate(lab) if not ls]
    groups = collections.defaultdict(list)
    for i, ls in enumerate(lab):
        for l in ls: groups[l].append(i)
    shared = {l: m for l, m in groups.items() if len(m) >= 2}; lg = max(shared.items(), key=lambda kv: len(kv[1])) if shared else (None, [])
    SG.extend(dict(scheme=sch, label=l, n_domains=len(m), domains=" ".join(names[i] for i in m)) for l, m in shared.items())
    comp = components(lab); comp_labels[sch] = comp; sizes = np.bincount(comp); big = np.argmax(sizes); mem = np.where(comp == big)[0]
    # does one single label cover the whole largest component, or is it held together by chaining across labels?
    covers = [l for l, m in groups.items() if set(mem) <= set(m)]
    ps = pair_set(lab); ids = P.set_index(["i", "j"])
    pid = pd.DataFrame([dict(a=names[a], b=names[b], id_short=ids.loc[(a, b), "id_short"], id_aln=ids.loc[(a, b), "id_aln"]) for a, b in ps]) if ps else pd.DataFrame(columns=["a","b","id_short","id_aln"])
    missed = pid[(pid.id_aln < NULL999)] if len(pid) else pid
    res.append(dict(scheme=sch, labelled=n - len(unl), unlabelled=len(unl), distinct_labels=len(groups), shared_labels=len(shared), domains_in_shared=len({i for m in shared.values() for i in m}),
        largest_exact_label=(lg[0], len(lg[1])), n_components=len(sizes), largest_component=int(sizes.max()), largest_comp_var_frac=float(wv[mem].sum() / wv.sum()),
        single_label_covers_largest=bool(covers), pairs_sharing=len(ps), pairs_missed_by_identity=len(missed),
        med_id_aln_sharing=float(pid.id_aln.median()) if len(pid) else np.nan, med_id_short_sharing=float(pid.id_short.median()) if len(pid) else np.nan))
    print(f"== {sch}\nlabelled {n - len(unl)} of 64; unlabelled: {unl}\ndistinct labels {len(groups)}; labels shared by >=2 domains: {len(shared)}; domains in a shared group: {len({i for m in shared.values() for i in m})}")
    print("shared groups (label: domains):")
    for l, m in sorted(shared.items(), key=lambda kv: -len(kv[1])): print(f"   {l}: {len(m)} -> {[names[i] for i in m]}")
    print(f"largest exact-label group: {lg[0]} with {len(lg[1])} domains | connected components (domains linked by any shared label): {len(sizes)}, sizes {sorted(sizes, reverse=True)[:8]}, largest {sizes.max()} domains = {wv[mem].sum()/wv.sum():.0%} of variants | one label covers the whole largest component: {bool(covers)}")
    print(f"pairs sharing a label: {len(ps)} (of 2,016) | identity of those pairs: median id_short {pid.id_short.median() if len(pid) else float('nan'):.3f}, median id_aln {pid.id_aln.median() if len(pid) else float('nan'):.3f} (all pairs: {P.id_short.median():.3f} / {P.id_aln.median():.3f}) | below the null's 99.9th percentile of id_aln ({NULL999:.3f}), i.e. not detectable by identity: {len(missed)}\n")
pd.DataFrame(SG).sort_values(["scheme", "n_domains"], ascending=[True, False]).to_csv(RESULTS / "label_shared_groups.csv", index=False)
R = pd.DataFrame(res); R["largest_exact_label"] = R.largest_exact_label.astype(str); R.to_csv(RESULTS / "label_group_summary.csv", index=False)
# chaining / lump check for combined rules, and fold preview
comb = {}
A = np.zeros((n, n), bool)
for sch in ("Pfam clan (clan, else family)", "CATH topology (C.A.T)"):
    c = comp_labels[sch]; A |= (c[:, None] == c[None, :]) & ~np.eye(n, dtype=bool) & (np.bincount(c)[c][:, None] > 1)
k = connected_components(coo_matrix(A), directed=False)[1]; comb["Pfam clan OR CATH topology (union)"] = k
Aid = np.zeros((n, n), bool); Aid[P.i, P.j] = Aid[P.j, P.i] = (P.id_aln >= NULL999).values
k2 = connected_components(coo_matrix(A | Aid), directed=False)[1]; comb["union: identity (id_aln >= %.3f) OR Pfam clan OR CATH topology" % NULL999] = k2
for lab, c in comb.items():
    sz = np.bincount(c); mem = np.where(c == np.argmax(sz))[0]; print(f"COMBINED {lab}: components {len(sz)}, largest {sz.max()} domains = {wv[mem].sum()/wv.sum():.0%} of variants, singletons {int((sz == 1).sum())}")
V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename"]); dom = dict(zip(T.DMS_filename, range(n))); vi = V.DMS_filename.map(dom).values
print("\n== regime C fold preview with these groupings (NOT frozen; seed", SPLIT_SEED, ")")
rows = []
for lab, c in list(comp_labels.items()) + list(comb.items()):
    g = c[vi]
    if len(set(g)) < N_FOLDS: print(f"{lab}: impossible ({len(set(g))} group)"); continue
    f = np.full(len(g), -1)
    for k_, (_, te) in enumerate(GroupKFold(N_FOLDS, shuffle=True, random_state=SPLIT_SEED).split(np.arange(len(g)), groups=g)): f[te] = k_
    cnt = np.bincount(f, minlength=N_FOLDS); print(f"{lab}: variants per fold {cnt.tolist()} (max/mean {cnt.max()/cnt.mean():.2f}), groups {len(set(g))}"); rows.append(dict(grouping=lab, variants_per_fold=" / ".join(f"{x:,}" for x in cnt), max_over_mean=round(cnt.max()/cnt.mean(), 2), groups=len(set(g))))
pd.DataFrame(rows).to_csv(RESULTS / "label_fold_preview.csv", index=False)

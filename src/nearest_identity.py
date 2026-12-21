"""Day 11 step 10: identity of every held-out domain to its nearest TRAINING domain, from the SAVED pairwise identities only. Nothing is aligned, modelled, scored or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    for each of the 64 domains, the training set is: development domains = the 56 development domains NOT in the same fold of fold_C_primary (data/processed/dev_splits.csv; the same training rule as regime C primary, where a whole bundle is in one fold);
         sealed domains = the 56 development domains (the final models were fitted on all development variants). The sealed domains are the members listed in results/sealed_bundles.csv.
         Identity as defined and logged on Day 3 (src/identity.py, docs/analysis_plan.md section 2): global BLOSUM62 alignment, gap open -10, extend -0.5; PRIMARY id_short = matches / length of the shorter sequence; id_aln = matches / alignment length is reported alongside.
         Per held-out domain: the highest id_short to any training domain (the nearest), which domain it is, the tie range of that pair over co-optimal alignments (saved columns id_short_min_tie, id_short_max_tie), the id_aln of the same pair, the highest id_aln (and its domain)
         and the median id_short to the training domains. Summary: minimum, quartiles, median, maximum and mean of the nearest identity over the held-out domains, dev and sealed separately, for both definitions; and, for reference, the saved pairwise real distribution
         (2,016 pairs) and the saved shuffled null (results/null_identity.csv.gz, 100,800 pairs): mean, sd, median, 99.9th percentile, maximum.
         Reading note (also in the viewer): the nearest identity is a maximum over many pairs, so it is expected to lie above the pair mean; the saved null holds no pair identifiers; a shuffled reference for a maximum over n pairs, treating the null pairs as exchangeable, is made in src/nearest_identity_null.py (step 11). The real pairs and the null are nearly identical (Log, Day 3).
Checks:  (1) independent recomputation: the same numbers are recomputed with a different code path (plain csv module and dicts, no pandas, no numpy) and must equal the file exactly (names and values); (2) every domain has 63 saved pairs; the nearest domain is never in the same fold (dev) or sealed (sealed);
         the number of training domains is 56 minus the fold size (dev) and 56 (sealed); fold_C_primary is one value per domain; (3) the real and null means round to the logged 0.208 and 0.207. --self-test damages one value and must be caught.
Inputs:  data/processed/pairwise_identity.csv, data/processed/dev_splits.csv (columns domain, fold_C_primary only), results/sealed_bundles.csv, results/null_identity.csv.gz.
Outputs: results/nearest_identity.csv (one row per domain), results/nearest_identity_summary.csv, results/logs/nearest_identity.txt (the printout).
Usage:   python -I src/nearest_identity.py
         python -I src/nearest_identity.py --self-test"""
import sys, pathlib, csv, argparse, statistics
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import numpy as np, pandas as pd
import no_sealed; no_sealed.install()

OUT = RESULTS / "nearest_identity.csv"; OUT_S = RESULTS / "nearest_identity_summary.csv"; LOG = RESULTS / "logs" / "nearest_identity.txt"
COLS = ["domain", "role", "fold", "n_training_domains", "nearest_id_short", "nearest_id_short_domain", "nearest_id_short_tie_min", "nearest_id_short_tie_max", "id_aln_of_that_pair", "nearest_id_aln", "nearest_id_aln_domain", "median_id_short_all_training", "ties_for_nearest_id_short"]

def read_inputs():
    P = pd.read_csv(PROCESSED / "pairwise_identity.csv")
    fold = pd.read_csv(PROCESSED / "dev_splits.csv", usecols=["domain", "fold_C_primary"]).drop_duplicates()
    assert fold.domain.is_unique and len(fold) == 56, "fold_C_primary must be one value per development domain"
    sealed = sorted(" ".join(pd.read_csv(RESULTS / "sealed_bundles.csv").members).split()); assert len(sealed) == 8
    return P, dict(zip(fold.domain, fold.fold_C_primary.astype(int))), sealed

def compute(P, fold, sealed):
    """pandas path: the table of the held-out domains."""
    L = pd.concat([P.rename(columns={"a": "x", "b": "y"}), P.rename(columns={"a": "y", "b": "x"})], ignore_index=True)       # both directions: x = the held-out domain, y = the other domain
    rows = []
    for d in sorted(set(fold) | set(sealed)):
        is_s = d in sealed; role = "sealed_final" if is_s else "dev_oof"; f = None if is_s else fold[d]
        train = [y for y in fold if is_s or fold[y] != f]; T = L[(L.x == d) & L.y.isin(train)]
        assert len(T) == len(train), (d, len(T), len(train))
        top = T.id_short.max(); best = T[T.id_short == top].sort_values("y").iloc[0]; topa = T.id_aln.max(); besta = T[T.id_aln == topa].sort_values("y").iloc[0]
        rows.append(dict(domain=d, role=role, fold=f, n_training_domains=len(train), nearest_id_short=top, nearest_id_short_domain=best.y, nearest_id_short_tie_min=best.id_short_min_tie, nearest_id_short_tie_max=best.id_short_max_tie,
                         id_aln_of_that_pair=best.id_aln, nearest_id_aln=topa, nearest_id_aln_domain=besta.y, median_id_short_all_training=float(T.id_short.median()), ties_for_nearest_id_short=int((T.id_short == top).sum())))
    return pd.DataFrame(rows, columns=COLS)

def recompute_plain(damage=False):
    """Independent path: csv module and dicts only. Returns {domain: (fold or None, n_train, nearest_id_short, nearest_domain, nearest_id_aln, nearest_aln_domain, median_id_short)}."""
    pair = {}
    for r in csv.DictReader(open(PROCESSED / "pairwise_identity.csv")):
        pair[(r["a"], r["b"])] = pair[(r["b"], r["a"])] = (float(r["id_short"]), float(r["id_aln"]))
    fold = {}
    for r in csv.DictReader(open(PROCESSED / "dev_splits.csv")): fold[r["domain"]] = int(r["fold_C_primary"])
    sealed = sorted(" ".join(r["members"] for r in csv.DictReader(open(RESULTS / "sealed_bundles.csv"))).split()); out = {}
    for d in sorted(list(fold) + sealed):
        s = d in sealed; train = [y for y in sorted(fold) if s or fold[y] != fold[d]]
        a = sorted(((pair[(d, y)][0], y) for y in train), key=lambda t: (-t[0], t[1])); b = sorted(((pair[(d, y)][1], y) for y in train), key=lambda t: (-t[0], t[1]))
        out[d] = (None if s else fold[d], len(train), a[0][0] + (0.001 if damage and d == "RCRO_LAMBD" else 0), a[0][1], b[0][0], b[0][1], statistics.median(pair[(d, y)][0] for y in train))
    return out

def compare(T, R):
    bad = []
    for r in T.itertuples():
        e = R[r.domain]; got = (None if pd.isna(r.fold) else int(r.fold), r.n_training_domains, r.nearest_id_short, r.nearest_id_short_domain, r.nearest_id_aln, r.nearest_id_aln_domain, r.median_id_short_all_training)
        for n_, a, b in zip(["fold", "n_training", "nearest_id_short", "nearest_domain", "nearest_id_aln", "nearest_aln_domain", "median_id_short"], got, e):
            if (isinstance(a, float) and abs(a - b) > 1e-12) or (not isinstance(a, float) and a != b): bad.append((r.domain, n_, a, b))
    return bad

def q(x): return dict(n=len(x), min=float(np.min(x)), q25=float(np.quantile(x, .25)), median=float(np.median(x)), q75=float(np.quantile(x, .75)), max=float(np.max(x)), mean=float(np.mean(x)), sd=float(np.std(x, ddof=1)) if len(x) > 1 else np.nan)

def summary(T, P, N):
    rows = []
    for g, t in (("nearest training domain, development domains (out-of-fold)", T[T.role == "dev_oof"]), ("nearest training domain, sealed domains", T[T.role == "sealed_final"])):
        for dfn, col in (("id_short", "nearest_id_short"), ("id_aln", "nearest_id_aln")): rows.append(dict(group=g, definition=dfn, p99_9=np.nan, **q(t[col].values)))
    for g, src in (("all 2016 real domain pairs (saved)", P), ("shuffled null, 100800 pairs (saved)", N)):
        for dfn in ("id_short", "id_aln"): rows.append(dict(group=g, definition=dfn, p99_9=float(np.quantile(src[dfn], .999)), **q(src[dfn].values)))
    return pd.DataFrame(rows, columns=["group", "definition", "n", "min", "q25", "median", "q75", "p99_9", "max", "mean", "sd"])

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    P, fold, sealed = read_inputs(); T = compute(P, fold, sealed); N = pd.read_csv(RESULTS / "null_identity.csv.gz")
    if a.self_test:
        bad = compare(T, recompute_plain(damage=True)); ok = len(bad) == 1 and bad[0][:2] == ("RCRO_LAMBD", "nearest_id_short"); say(f"self-test: a value damaged by 0.001 in RCRO_LAMBD: {len(bad)} difference(s) found {bad} -> {'PASS' if ok else 'FAIL'}"); raise SystemExit(0 if ok else 1)
    # checks
    bad = compare(T, recompute_plain()); say(f"independent recomputation (csv module and dicts, no pandas): {len(T) * 7 - len(bad)} of {len(T) * 7} values equal ({len(bad)} differences)"); [say("  DIFFERENT", b) for b in bad[:10]]
    ok_pairs = all(((P.a == d) | (P.b == d)).sum() == 63 for d in T.domain); say(f"every one of the 64 domains has 63 saved pairs: {ok_pairs}")
    ok_train = all((r.n_training_domains == 56) if r.role == "sealed_final" else (r.n_training_domains == 56 - sum(v == r.fold for v in fold.values())) for r in T.itertuples()); say(f"training-set sizes: sealed 56; development 56 minus the size of its fold: {ok_train}")
    ok_near = all((r.nearest_id_short_domain in fold) and (r.role == "sealed_final" or fold[r.nearest_id_short_domain] != r.fold) for r in T.itertuples()); say(f"every nearest domain is a development domain and, for a development domain, in another fold: {ok_near}")
    ok_means = (round(P.id_short.mean(), 3), round(N.id_short.mean(), 3)) == (0.208, 0.207); say(f"saved pair means round to the logged 0.208 (real) and 0.207 (null): {ok_means} ({P.id_short.mean():.4f}, {N.id_short.mean():.4f})")
    if not (not bad and ok_pairs and ok_train and ok_near and ok_means): raise SystemExit("a check failed: nothing written")
    S = summary(T, P, N); T.to_csv(OUT, index=False); S.to_csv(OUT_S, index=False); say(f"\nwrote {OUT.relative_to(ROOT)} ({len(T)} rows) and {OUT_S.relative_to(ROOT)}")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20); say("\nsummary (identity as fraction; nearest = highest identity to a training domain):"); say(S.round(4).to_string(index=False))
    say(f"\nties for the nearest id_short (more than one training domain with the same highest value): {int((T.ties_for_nearest_id_short > 1).sum())} of 64 domains")
    for role in ("dev_oof", "sealed_final"):
        t = T[T.role == role].sort_values("nearest_id_short"); say(f"{role}: lowest nearest id_short {t.iloc[0].nearest_id_short:.3f} ({t.iloc[0].domain} to {t.iloc[0].nearest_id_short_domain}); highest {t.iloc[-1].nearest_id_short:.3f} ({t.iloc[-1].domain} to {t.iloc[-1].nearest_id_short_domain})")
    LOG.parent.mkdir(exist_ok=True); LOG.write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

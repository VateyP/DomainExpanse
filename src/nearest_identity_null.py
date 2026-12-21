"""Day 11 step 11: a shuffled reference for the NEAREST training domain (a maximum over n pairs), from the SAVED shuffled-pair identities only. Nothing is aligned, modelled, scored or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    The nearest identity of a held-out domain is the highest identity over its n training domains, so it must be compared with a null for a MAXIMUM over n pairs, not with the null for a single pair.
         From results/null_identity.csv.gz (100,800 identities of shuffled-sequence pairs, columns id_short and id_aln) draw NEAREST_NULL_DRAWS = 10,000 sets of n pairs and take the maximum of each set, for every n that occurs:
         n = n_training_domains of results/nearest_identity.csv (development domains: the development domains in the other C-primary folds, 43 or 46; sealed domains: all 56 development domains).
         One random stream per n: numpy default_rng([NEAREST_NULL_SEED, n]) (config.py); the draws are independent and with replacement from the 100,800 saved rows; id_short and id_aln of a draw come from the same row.
         ASSUMPTION, stated: the null file has NO pair identifiers (no domain names, no lengths), so its pairs cannot be matched to a held-out domain and are treated as EXCHANGEABLE. The null therefore does not know the lengths of the real domain or its training domains, and the pairs of one real domain are not independent in reality.
         Per domain: how many of the 10,000 null maxima are at or above the observed nearest identity (id_short is primary; id_aln alongside). These counts are descriptive; no test, no threshold and no p-value is reported.
Checks (--check re-runs them on the SAVED files; the main run runs them after writing; --self-test damages data and must be caught):
         (1) the saved distribution is reproduced exactly by drawing again from results/null_identity.csv.gz with the same seed;
         (2) the saved summary and the per-domain table are reproduced from the saved distribution by a different code path (csv module, sorted lists, linear-interpolation quantiles, no numpy, no pandas), within 1e-12;
         (3) every saved maximum is a value that occurs in the null file;
         (4) exact cross-check without any random draw: for i.i.d. draws from the saved null the maximum of n has P(max <= x) = F(x)^n (F = empirical distribution of the null file); the saved mean must lie within 4 standard errors of the exact mean, and for each of the 64 domains the saved fraction at or above the observed nearest identity within 4 binomial standard errors of the exact fraction.
Inputs:  results/null_identity.csv.gz, results/nearest_identity.csv (domain, role, n_training_domains, nearest_id_short, nearest_id_aln).
Outputs: results/nearest_identity_null_dist.csv.gz (n_training, draw, max_id_short, max_id_aln), results/nearest_identity_null_summary.csv (one row per n and definition), results/nearest_identity_null_domains.csv (one row per domain), results/logs/nearest_identity_null.txt.
Usage:   python -I src/nearest_identity_null.py
         python -I src/nearest_identity_null.py --check
         python -I src/nearest_identity_null.py --self-test"""
import sys, pathlib, csv, gzip, math, argparse
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import numpy as np, pandas as pd
import no_sealed; no_sealed.install()

NULL = RESULTS / "null_identity.csv.gz"; NEAR = RESULTS / "nearest_identity.csv"
DIST = RESULTS / "nearest_identity_null_dist.csv.gz"; SUMM = RESULTS / "nearest_identity_null_summary.csv"; DOM = RESULTS / "nearest_identity_null_domains.csv"; LOG = RESULTS / "logs" / "nearest_identity_null.txt"
QS = [("q025", .025), ("q05", .05), ("q25", .25), ("median", .5), ("q75", .75), ("q95", .95), ("q975", .975), ("q99", .99)]
DEFS = [("id_short", "max_id_short", "nearest_id_short"), ("id_aln", "max_id_aln", "nearest_id_aln")]
SUM_COLS = ["n_training", "definition", "draws", "n_domains", "mean", "sd", "min"] + [k for k, _ in QS] + ["max"]
DOM_COLS = ["domain", "role", "n_training", "observed_id_short", "null_median_id_short", "null_ge_observed_id_short", "frac_null_ge_observed_id_short", "observed_id_aln", "null_median_id_aln", "null_ge_observed_id_aln", "frac_null_ge_observed_id_aln"]

# ---- main path (numpy) ----
def draw(N, ns):
    out = []
    for n in sorted(ns):
        rng = np.random.default_rng([NEAREST_NULL_SEED, n]); idx = rng.integers(0, len(N), size=(NEAREST_NULL_DRAWS, n))
        out.append(pd.DataFrame(dict(n_training=n, draw=np.arange(NEAREST_NULL_DRAWS), max_id_short=N.id_short.values[idx].max(axis=1), max_id_aln=N.id_aln.values[idx].max(axis=1))))
    return pd.concat(out, ignore_index=True)

def summarise(D, T):
    rows = []
    for n, g in D.groupby("n_training"):
        for dfn, col, _ in DEFS:
            x = g[col].values; rows.append(dict(n_training=int(n), definition=dfn, draws=len(x), n_domains=int((T.n_training_domains == n).sum()), mean=float(x.mean()), sd=float(x.std(ddof=1)), min=float(x.min()), **{k: float(np.quantile(x, p)) for k, p in QS}, max=float(x.max())))
    return pd.DataFrame(rows, columns=SUM_COLS)

def per_domain(D, T):
    rows = []
    for r in T.itertuples():
        g = D[D.n_training == r.n_training_domains]; row = dict(domain=r.domain, role=r.role, n_training=int(r.n_training_domains))
        for dfn, col, obs in DEFS:
            o = float(getattr(r, obs)); c = int((g[col].values >= o).sum()); row.update({f"observed_{dfn}": o, f"null_median_{dfn}": float(np.median(g[col].values)), f"null_ge_observed_{dfn}": c, f"frac_null_ge_observed_{dfn}": c / len(g)})
        rows.append(row)
    return pd.DataFrame(rows, columns=DOM_COLS)

# ---- independent path (csv module, sorted lists; no numpy, no pandas) ----
def quant(sorted_x, p):
    """linear interpolation between order statistics (the numpy default)"""
    h = (len(sorted_x) - 1) * p; lo = math.floor(h); hi = min(lo + 1, len(sorted_x) - 1); return sorted_x[lo] + (h - lo) * (sorted_x[hi] - sorted_x[lo])

def read_saved():
    dist = {}
    with gzip.open(DIST, "rt") as f:
        for r in csv.DictReader(f): dist.setdefault(int(r["n_training"]), []).append((int(r["draw"]), float(r["max_id_short"]), float(r["max_id_aln"])))
    summ = {(int(r["n_training"]), r["definition"]): r for r in csv.DictReader(open(SUMM))}; dom = {r["domain"]: r for r in csv.DictReader(open(DOM))}
    return dist, summ, dom

def check_saved(damage=None):
    """All four checks on the SAVED files. damage in (None, 'summary', 'dist', 'domain') damages one number in memory (self-test). Returns (list of failures, list of messages)."""
    bad, msg = [], []
    dist, summ, dom = read_saved(); N = pd.read_csv(NULL); T = pd.read_csv(NEAR)
    if damage == "summary": k = sorted(summ)[0]; summ[k] = dict(summ[k]); summ[k]["median"] = str(float(summ[k]["median"]) + 1e-6)
    if damage == "dist": n0 = sorted(dist)[0]; d, a, b = dist[n0][7]; dist[n0][7] = (d, a + 1e-6, b)
    if damage == "domain": k = sorted(dom)[0]; dom[k] = dict(dom[k]); dom[k]["null_ge_observed_id_short"] = str(int(dom[k]["null_ge_observed_id_short"]) + 1)
    ns = sorted(T.n_training_domains.unique()); ok = sorted(dist) == [int(n) for n in ns] and all(len(v) == NEAREST_NULL_DRAWS and [t[0] for t in v] == list(range(NEAREST_NULL_DRAWS)) for v in dist.values())
    msg.append(f"saved distribution: n values {sorted(dist)}, {NEAREST_NULL_DRAWS} draws each, draw index 0..{NEAREST_NULL_DRAWS - 1}: {ok}"); bad += [] if ok else ["distribution shape"]
    # (1) exact reproduction by drawing again
    D2 = draw(N, ns); nb = 0
    for n in ns:
        s = dist[int(n)]; g = D2[D2.n_training == n]
        nb += sum(1 for (d, a, b), x, y in zip(s, g.max_id_short.values, g.max_id_aln.values) if a != x or b != y)
    msg.append(f"(1) re-draw from {NULL.name} with seed {NEAREST_NULL_SEED}: {NEAREST_NULL_DRAWS * len(ns) - nb} of {NEAREST_NULL_DRAWS * len(ns)} saved maxima identical ({nb} different)"); bad += [] if nb == 0 else ["re-draw"]
    # (2) summary and domain table from the saved distribution, plain python
    nd = 0; nv = 0
    for n in ns:
        n = int(n)
        for j, (dfn, _, _) in enumerate(DEFS):
            x = sorted(t[1 + j] for t in dist[n]); m = sum(x) / len(x); sd = math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1)); want = dict(mean=m, sd=sd, min=x[0], max=x[-1], **{k: quant(x, p) for k, p in QS}); got = summ[(n, dfn)]
            for k, v in want.items():
                nv += 1; nd += abs(float(got[k]) - v) > 1e-12
            nv += 2; nd += int(got["draws"]) != len(x); nd += int(got["n_domains"]) != int((T.n_training_domains == n).sum())
    obs_cols = {"id_short": "nearest_id_short", "id_aln": "nearest_id_aln"}
    for r in T.itertuples():
        n = r.n_training_domains
        for j, (dfn, _, _) in enumerate(DEFS):
            x = sorted(t[1 + j] for t in dist[n]); o = float(getattr(r, obs_cols[dfn])); c = sum(1 for v in x if v >= o); got = dom[r.domain]
            for k, v in ((f"null_ge_observed_{dfn}", c), (f"frac_null_ge_observed_{dfn}", c / len(x)), (f"null_median_{dfn}", quant(x, .5)), (f"observed_{dfn}", o)):
                nv += 1; nd += abs(float(got[k]) - v) > 1e-12
    msg.append(f"(2) summary ({len(summ)} rows) and per-domain table ({len(dom)} rows) recomputed from the saved distribution by csv module and sorted lists: {nv - nd} of {nv} values equal ({nd} different)"); bad += [] if nd == 0 else ["summary or domain table"]
    # (3) every saved maximum occurs in the null file
    vs, va = set(N.id_short.values.tolist()), set(N.id_aln.values.tolist()); miss = sum(1 for v in dist.values() for (_, a, b) in v if a not in vs or b not in va)
    msg.append(f"(3) every saved maximum is a value that occurs in {NULL.name}: {sum(len(v) for v in dist.values()) - miss} of {sum(len(v) for v in dist.values())}"); bad += [] if miss == 0 else ["value not in null file"]
    # (4) exact distribution of the maximum of n i.i.d. draws: P(max <= x) = F(x)^n
    worst = 0.0; nbad = 0
    for dfn, col, _ in DEFS[:1]:
        vals = np.sort(N.id_short.values); u, cnt = np.unique(vals, return_counts=True); F = np.cumsum(cnt) / len(vals)
        for n in ns:
            n = int(n); pm = np.diff(np.concatenate([[0.0], F ** n])); mean = float((pm * u).sum()); sd = math.sqrt(float((pm * (u - mean) ** 2).sum())); x = np.array([t[1] for t in dist[n]]); z = abs(x.mean() - mean) / (sd / math.sqrt(len(x))); worst = max(worst, z); nbad += z > 4
        for r in T.itertuples():
            n = int(r.n_training_domains); o = float(r.nearest_id_short); Fm = float(F[np.searchsorted(u, o, side="left") - 1]) if np.searchsorted(u, o, side="left") > 0 else 0.0; p = 1 - Fm ** n   # P(max >= o) = 1 - P(max < o) = 1 - F(<o)^n
            s = float(dom[r.domain]["frac_null_ge_observed_id_short"]); z = abs(s - p) / max(math.sqrt(p * (1 - p) / NEAREST_NULL_DRAWS), 1e-4); worst = max(worst, z); nbad += z > 4
    msg.append(f"(4) exact cross-check (P(max <= x) = F(x)^n): largest deviation {worst:.2f} standard errors over {len(ns)} means and 64 domain fractions; more than 4: {nbad}"); bad += [] if nbad == 0 else ["exact cross-check"]
    return bad, msg

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    if a.self_test:
        ok = True
        for dmg in ("summary", "dist", "domain"):
            bad, _ = check_saved(damage=dmg); caught = len(bad) > 0; say(f"self-test: a {dmg} number damaged in memory: failures {bad} -> {'caught' if caught else 'NOT CAUGHT'}"); ok &= caught
        bad, _ = check_saved(); say(f"self-test: undamaged saved files: failures {bad} -> {'PASS' if not bad else 'FAIL'}"); ok &= not bad; say("SELF-TEST " + ("PASS" if ok else "FAIL")); raise SystemExit(0 if ok else 1)
    if a.check:
        bad, msg = check_saved(); [say(m) for m in msg]; say("CHECK " + ("PASS" if not bad else "FAIL " + str(bad))); raise SystemExit(0 if not bad else 1)
    N = pd.read_csv(NULL); T = pd.read_csv(NEAR); assert len(N) == 100800 and len(T) == 64
    D = draw(N, set(T.n_training_domains)); S = summarise(D, T); P = per_domain(D, T)
    D.to_csv(DIST, index=False, compression=dict(method="gzip", mtime=0)); S.to_csv(SUMM, index=False); P.to_csv(DOM, index=False)
    say(f"drew {NEAREST_NULL_DRAWS} sets of n pairs for n in {sorted(int(n) for n in set(T.n_training_domains))} from {len(N)} saved shuffled pairs; seed [{NEAREST_NULL_SEED}, n]; wrote {DIST.relative_to(ROOT)}, {SUMM.relative_to(ROOT)}, {DOM.relative_to(ROOT)}")
    bad, msg = check_saved(); [say(m) for m in msg]
    if bad: raise SystemExit("a check failed: " + str(bad))
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    say("\nnull maximum, id_short (identity as fraction):"); say(S[S.definition == "id_short"].round(4).to_string(index=False)); say("\nnull maximum, id_aln:"); say(S[S.definition == "id_aln"].round(4).to_string(index=False))
    say("\nobserved nearest identity against the null maximum with the same n (descriptive counts, no test):")
    for role in ("dev_oof", "sealed_final"):
        p = P[P.role == role]; k = len(p)
        for dfn in ("id_short", "id_aln"):
            f = p[f"frac_null_ge_observed_{dfn}"]; say(f"  {role} {dfn}: {k} domains; observed nearest above the null median in {int((p[f'observed_{dfn}'] > p[f'null_median_{dfn}']).sum())}; null fraction at or above the observed: min {f.min():.4f}, median {f.median():.4f}, max {f.max():.4f}; domains with fraction below 0.05: {int((f < .05).sum())}; below 0.01: {int((f < .01).sum())}; above 0.50: {int((f > .5).sum())}")
    LOG.parent.mkdir(exist_ok=True); LOG.write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

"""[Stratified redraw of C, owner decision 2026-12-12: C = the bundle containing SEAL_C_FORCED_DOMAIN plus a one-pass seeded draw; archives the first draw; runs once.]
Seal a held-out set (about 20% of the variants) to be scored once, and write the development set (the other 80%). Owner decision 2026-12-12; rules and seed are in src/config.py (SEAL_*), written before this ran.
Fixed order, no overlaps: C = whole bundles of the frozen combined-label rule (never the 13-domain bundle), B = whole (domain, position) groups from non-sealed domains, A = random variants from what remains not at a sealed B position.
Mode `--verify-only` (any time): redraws everything into a temporary directory and compares the SHA-256 of the regenerated sealed identifiers and dev set with the frozen values; touches no frozen file. Mode `--strip-scores` (run once, after the redraw): takes the score column out of the sealed file (identifiers only: domain, position, mutant, regime). Inputs: data/processed/single_substitutions.csv.gz, domain_labels.csv. Outputs: data/processed/sealed_heldout.csv (identifiers only), data/processed/dev_set.csv, results/sealed_summary.csv, results/sealed_per_domain.csv, results/sealed_bundles.csv (log: results/logs/seal_heldout.txt)."""
import sys, hashlib, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from split_tools import label_sets, bundles

SEALED_FILE = PROCESSED / "sealed_heldout.csv"           # named here only (and in check_splits_independent.py), never in config.py

def largest_remainder(total, weights):
    w = np.asarray(weights, float); raw = total * w / w.sum(); k = np.floor(raw).astype(int); rem = total - k.sum()
    for i in np.argsort(-(raw - k), kind="stable")[:rem]: k[i] += 1
    return k

def main(verify_only=False):
    V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant"] + ([] if verify_only else ["DMS_score"]))          # --verify-only never loads a score
    V["domain"] = V.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True); V["position"] = V.mutant.str[1:-1].astype(int); V = V.reset_index(drop=True)
    N = len(V); DL = pd.read_csv(PROCESSED / "domain_labels.csv"); doms = DL.domain.tolist(); L = label_sets(DL)
    nvar = V.domain.value_counts(); comp = bundles(doms, L); sizes = np.bincount(comp)
    old = pd.read_csv(DOMAIN_GROUPS_FILE).set_index("domain").component        # archived frozen bundles: confirm the rule reproduces them
    same = {frozenset(np.array(doms)[comp == c]) for c in set(comp)} == {frozenset(old[old == c].index) for c in set(old)}; assert same, "bundles differ from the frozen Day 3 components"
    big = int(np.argmax(sizes)); eligible = [c for c in sorted(set(comp)) if c != big]
    print(f"bundles: {len(sizes)}; excluded largest bundle ({sizes[big]} domains, {sum(nvar[d] for d in np.array(doms)[comp == big]):,} variants); eligible bundles {len(eligible)}")
    bdom = {c: [str(x) for x in np.array(doms)[comp == c]] for c in eligible}; bvar = {c: int(sum(nvar[d] for d in bdom[c])) for c in eligible}

    # ---- C (stratified redraw; rule frozen in config.py and plan section 6f before this ran; ONE pass, no retries) ----
    old_ok = verify_only or SEALED_FILE.exists() and hashlib.sha256(SEALED_FILE.read_bytes()).hexdigest() == SEALED_V1_SHA256
    if not old_ok: raise SystemExit("refusing to run: the sealed file is absent or is not the first draw (SEALED_V1_SHA256); the redraw runs once")
    forced = int(comp[doms.index(SEAL_C_FORCED_DOMAIN)]); assert forced != big and forced in eligible
    picked = [forced]; nd = len(bdom[forced]); nv = bvar[forced]; assert nd <= SEAL_C_DOMAINS_MAX and nv / N <= SEAL_C_MAX_FRAC
    rest = [c for c in eligible if c != forced]; rng = np.random.default_rng([SEAL_SEED, 1]); order = [rest[i] for i in rng.permutation(len(rest))]; skipped = []
    print(f"C: forced bundle {forced} ({SEAL_C_FORCED_DOMAIN}): {bdom[forced]}, {nv:,} variants; seeded order of the other {len(rest)} eligible bundles: {order}")
    for c in order:
        if nd >= SEAL_C_DOMAINS_MIN: break
        if nd + len(bdom[c]) <= SEAL_C_DOMAINS_MAX and (nv + bvar[c]) / N <= SEAL_C_MAX_FRAC: picked.append(c); nd += len(bdom[c]); nv += bvar[c]
        else: skipped.append(c)
    if nd < SEAL_C_DOMAINS_MIN: raise SystemExit(f"constraints cannot be met in one pass: {nd} domains < {SEAL_C_DOMAINS_MIN}; nothing written")
    chosen = picked; attempt = 1; print(f"bundles skipped because they would break a limit: {skipped}")
    c_domains = sorted(d for c in chosen for d in bdom[c]); print(f"C: attempt {attempt}; {len(chosen)} bundles, {len(c_domains)} domains, {sum(bvar[c] for c in chosen):,} variants ({sum(bvar[c] for c in chosen)/N:.2%})")
    for c in chosen: print(f"   {'FORCED ' if c == forced else ''}bundle {c}: {len(bdom[c])} domains, {bvar[c]:,} variants: {bdom[c]}  labels: {sorted(set().union(*[L[d] for d in bdom[c]]))}")
    V["sealed_regime"] = ""; V["sealed_group"] = ""
    mC = V.domain.isin(c_domains); V.loc[mC, "sealed_regime"] = "C"; V.loc[mC, "sealed_group"] = V[mC].domain.map({d: f"bundle{c}" for c in chosen for d in bdom[c]})

    # ---- B ----
    ns_domains = sorted(set(V.domain[~mC])); G = V[~mC].groupby(["domain", "position"]).size().rename("n").reset_index(); mean_size = G.n.mean(); P = int(round(SEAL_B_TARGET / mean_size))
    npos = G.groupby("domain").size().reindex(ns_domains); rngB = np.random.default_rng([SEAL_SEED, 2]); chosenB = None
    for attemptB in range(1, SEAL_MAX_ATTEMPTS + 1):
        k = largest_remainder(P, npos.values); sel = []
        for d, kd in zip(ns_domains, k):
            if kd: sel += [(d, int(p)) for p in rngB.choice(np.sort(G[G.domain == d].position.values), kd, replace=False)]
        keyset = set(sel); tot = int(G.set_index(["domain", "position"]).loc[sel].n.sum())
        if abs(tot - SEAL_B_TARGET) / SEAL_B_TARGET <= SEAL_TOL: chosenB = keyset; break
    assert chosenB, "no B draw within tolerance"
    mB = pd.Series([(d, p) in chosenB for d, p in zip(V.domain, V.position)], index=V.index) & ~mC
    V.loc[mB, "sealed_regime"] = "B"; V.loc[mB, "sealed_group"] = V[mB].domain + "|" + V[mB].position.astype(str)
    print(f"B: attempt {attemptB}; {len(chosenB)} (domain, position) groups, {int(mB.sum()):,} variants (target {SEAL_B_TARGET:,}, within {SEAL_TOL:.0%})")

    # ---- A ----
    rem = V[(V.sealed_regime == "")]; nrem = rem.domain.value_counts().reindex(ns_domains); q = largest_remainder(SEAL_A_TARGET, nrem.values); rngA = np.random.default_rng([SEAL_SEED, 3]); idxA = []
    for d, qd in zip(ns_domains, q):
        if qd: idxA += list(rngA.choice(rem.index[rem.domain == d].values, qd, replace=False))
    V.loc[idxA, "sealed_regime"] = "A"
    print(f"A: {len(idxA):,} variants drawn from {len(rem):,} remaining non-sealed variants not at a sealed B position")

    # ---- write ----
    sealed = V[V.sealed_regime != ""][["domain", "DMS_filename", "mutant", "position"] + ([] if verify_only else ["DMS_score"]) + ["sealed_regime", "sealed_group"]]; dev = V[V.sealed_regime == ""][["domain", "DMS_filename", "mutant", "position"]]
    key = lambda d: set(zip(d.DMS_filename, d.mutant)); assert len(sealed) + len(dev) == N and not (key(sealed) & key(dev)) and len(key(sealed)) == len(sealed)
    assert not (set(sealed[sealed.sealed_regime == "C"].domain) & set(dev.domain)); sb = sealed[sealed.sealed_regime == "B"]; assert not (set(zip(sb.domain, sb.position)) & set(zip(dev.domain, dev.position)))
    if verify_only: return verify(sealed, dev)
    FIRST = ROOT / "superseded" / "first_draw"; FIRST.mkdir(parents=True, exist_ok=True)           # archive the first draw (hash-verified) only now that the redraw has met its constraints
    import shutil; shutil.move(str(SEALED_FILE), FIRST / "sealed_heldout.csv"); assert hashlib.sha256((FIRST / "sealed_heldout.csv").read_bytes()).hexdigest() == SEALED_V1_SHA256
    print(f"archived first draw -> superseded/first_draw/sealed_heldout.csv  sha256 {SEALED_V1_SHA256}")
    sealed[["domain", "position", "mutant", "sealed_regime"]].rename(columns={"sealed_regime": "regime"}).to_csv(SEALED_FILE, index=False)      # identifiers only; scores are joined by src/final_eval.py
    dev.to_csv(DEV_SET_FILE, index=False)
    S = pd.DataFrame([dict(regime=r, domains=int(sealed[sealed.sealed_regime == r].domain.nunique()), variants=int((sealed.sealed_regime == r).sum()), share_of_all=float((sealed.sealed_regime == r).sum() / N)) for r in ["C", "B", "A"]]
                     + [dict(regime="total sealed", domains=int(sealed.domain.nunique()), variants=len(sealed), share_of_all=len(sealed) / N), dict(regime="development", domains=int(dev.domain.nunique()), variants=len(dev), share_of_all=len(dev) / N)])
    S.to_csv(RESULTS / "sealed_summary.csv", index=False)
    PD = pd.DataFrame({"domain": nvar.index, "variants": nvar.values}).set_index("domain")
    for r in ["C", "B", "A"]: PD[f"sealed_{r}"] = sealed[sealed.sealed_regime == r].domain.value_counts().reindex(PD.index).fillna(0).astype(int)
    PD["sealed_total"] = PD[["sealed_C", "sealed_B", "sealed_A"]].sum(axis=1); PD["dev_variants"] = PD.variants - PD.sealed_total; PD["sealed_share"] = PD.sealed_total / PD.variants; PD.reset_index().sort_values("domain").to_csv(RESULTS / "sealed_per_domain.csv", index=False)
    pd.DataFrame([dict(bundle=c, rule=("forced (" + SEAL_C_FORCED_DOMAIN + ")" if c == forced else "seeded draw"), domains=len(bdom[c]), variants=bvar[c], members=" ".join(bdom[c]), labels=" ".join(sorted(set().union(*[L[d] for d in bdom[c]])))) for c in chosen]).to_csv(RESULTS / "sealed_bundles.csv", index=False)
    pd.set_option("display.width", 250); print("\nsealed share per regime and in total:\n" + S.round(4).to_string(index=False)); print("\nper-domain counts (variants; sealed by regime; development):\n" + PD.reset_index().to_string(index=False))
    hs = hashlib.sha256(SEALED_FILE.read_bytes()).hexdigest(); (RESULTS / "sealed_sha256.txt").write_text(hs + "\n")          # so that other scripts can gate on the hash without opening the sealed file
    print("\nsha256 sealed_heldout.csv", hs); print("sha256 dev_set.csv       ", hashlib.sha256(DEV_SET_FILE.read_bytes()).hexdigest())

def verify(sealed, dev):
    """--verify-only: write the regenerated identifier-only sealed file and the dev set into a TEMPORARY directory, compare their SHA-256 with the frozen values in config.py, and show
    that the frozen files were not touched (size and modification time only; the frozen sealed file is never opened). Writes nothing under data/, results/ or superseded/."""
    import tempfile, shutil
    frozen = {"sealed_heldout.csv": (SEALED_FILE, SEALED_SHA256_FROZEN), "dev_set.csv": (DEV_SET_FILE, DEV_SET_SHA256_FROZEN)}
    before = {k: (p.stat().st_size, p.stat().st_mtime_ns) for k, (p, _) in frozen.items()}; tmp = pathlib.Path(tempfile.mkdtemp(prefix="seal_verify_"))
    try:
        sealed[["domain", "position", "mutant", "sealed_regime"]].rename(columns={"sealed_regime": "regime"}).to_csv(tmp / "sealed_heldout.csv", index=False); dev.to_csv(tmp / "dev_set.csv", index=False)
        ok = True
        for k, (p, h) in frozen.items():
            got = hashlib.sha256((tmp / k).read_bytes()).hexdigest(); ok &= got == h; print(f"VERIFY {k}: regenerated {got}  frozen {h}  {'MATCH' if got == h else 'DIFFERS'}")
    finally: shutil.rmtree(tmp, ignore_errors=True)
    after = {k: (p.stat().st_size, p.stat().st_mtime_ns) for k, (p, _) in frozen.items()}; print("frozen files untouched (size and mtime unchanged):", before == after, "| temporary directory removed:", not tmp.exists())
    print("VERIFY RESULT:", "REPRODUCED" if ok and before == after else "FAILED"); return 0 if ok and before == after else 1

def strip_scores():
    """Owner request 2026-12-12: the sealed file carries identifiers only (domain, position, mutant, regime). Reads the existing file WITHOUT parsing its score column,
    archives it (hash-verified) in superseded/sealed_with_scores/, writes the identifier-only file and its hash. Runs once (the current file must be the with-scores file)."""
    import shutil
    h = hashlib.sha256(SEALED_FILE.read_bytes()).hexdigest()
    if h != SEALED_WITH_SCORES_SHA256: raise SystemExit("refusing to run: the sealed file is not the with-scores file (already stripped?)")
    ids = pd.read_csv(SEALED_FILE, usecols=["domain", "position", "mutant", "sealed_regime"]).rename(columns={"sealed_regime": "regime"})[["domain", "position", "mutant", "regime"]]
    S = pd.read_csv(RESULTS / "sealed_summary.csv").set_index("regime"); assert len(ids) == int(S.loc["total sealed", "variants"]) and not ids.duplicated(["domain", "mutant"]).any()
    assert (ids.position.astype(str) == ids.mutant.str[1:-1]).all() and set(ids.regime) == {"A", "B", "C"}
    arch = ROOT / "superseded" / "sealed_with_scores"; arch.mkdir(parents=True, exist_ok=True); shutil.move(str(SEALED_FILE), arch / "sealed_heldout_with_scores.csv")
    assert hashlib.sha256((arch / "sealed_heldout_with_scores.csv").read_bytes()).hexdigest() == h
    ids.to_csv(SEALED_FILE, index=False); hs = hashlib.sha256(SEALED_FILE.read_bytes()).hexdigest(); (RESULTS / "sealed_sha256.txt").write_text(hs + "\n")
    print(f"archived the with-scores file -> superseded/sealed_with_scores/sealed_heldout_with_scores.csv  sha256 {h}")
    print(f"identifier-only sealed file: {len(ids):,} rows, columns {list(ids.columns)}; regimes {ids.regime.value_counts().to_dict()}")
    print("sha256 sealed_heldout.csv (identifiers only)", hs)

if __name__ == "__main__":
    if "--verify-only" in sys.argv: sys.exit(main(verify_only=True))
    strip_scores() if "--strip-scores" in sys.argv else main()

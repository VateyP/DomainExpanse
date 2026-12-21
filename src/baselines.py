"""Day 4: baseline predictions B0, B1, B2, RANDOM and POS_MEAN (regime A only). Out-of-fold only. Protocol: docs/analysis_plan.md section 6d (rules unchanged).
Library (no command line), used by baseline_metrics.py. Reads ONLY the development splits (data/processed/dev_splits.csv, hash-checked) plus single_substitutions.csv.gz, variant_flags.csv and position_maps.csv; the sealed held-out file is unreadable here (no_sealed.py)."""
import sys, pathlib, math, numpy as np, pandas as pd
from Bio.Align import substitution_matrices
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
import no_sealed; no_sealed.install()
REGIMES = {"A": "fold_A", "B": "fold_B", "C_primary": "fold_C_primary", "C_whole": "fold_C_whole", "C_30": "fold_C_30"}

def _plan_hash(name):
    import re
    m = re.search(name + r"\.csv`[^\n]*?sha256 `([0-9a-f]{64})`", PLAN_FILE.read_text()); assert m, f"frozen sha256 of {name}.csv not found in the plan banner"; return m.group(1)

def verify_splits():
    """Stop with an error unless dev_splits.csv and dev_set.csv match the sha256 values frozen in docs/analysis_plan.md and in config.py."""
    import hashlib
    for name, path, const in [("dev_splits", DEV_SPLITS_FILE, DEV_SPLITS_SHA256_FROZEN), ("dev_set", DEV_SET_FILE, DEV_SET_SHA256_FROZEN)]:
        actual = hashlib.sha256(path.read_bytes()).hexdigest(); frozen = _plan_hash(name)
        if frozen != const: raise SystemExit(f"STOP: plan hash of {name}.csv {frozen} differs from config {const}")
        if actual != frozen: raise SystemExit(f"STOP: {name}.csv sha256 {actual} differs from the value frozen in the plan {frozen}")

def load():
    verify_splits()
    S = pd.read_csv(DEV_SPLITS_FILE); n0 = len(S); V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"]); F = pd.read_csv(VARIANT_FLAGS_FILE)[["DMS_filename", "mutant", "near_limit"]]
    S = S.merge(V.rename(columns={"DMS_score": "score"}), on=["DMS_filename", "mutant"], how="left", validate="1:1").merge(F, on=["DMS_filename", "mutant"], how="left", validate="1:1")
    assert len(S) == n0 and S.score.notna().all() and S.near_limit.notna().all(); S["near_limit"] = S.near_limit.astype(bool); S["wt"] = S.mutant.str[0]; S["mt"] = S.mutant.str[-1]
    M = pd.read_csv(PROCESSED / "position_maps.csv").rename(columns={"target_pos": "position"}); M["rsa"] = M.rsa.clip(0, 1)
    M["rsa"] = M.rsa.fillna(M.groupby("DMS_filename").rsa.transform("median"))      # positions without RSA: domain median (no labels used)
    S = S.merge(M[["DMS_filename", "position", "rsa"]], on=["DMS_filename", "position"], how="left", validate="m:1"); assert S.rsa.notna().all() and len(S) == n0
    return S

def b0_predict(S, fold_col):
    """Mean score by (wt, mt) pair on training folds; fallback mutant-aa mean, then global training mean. Returns predictions and fallback counts."""
    pred = np.full(len(S), np.nan); fb = {"pair": 0, "mutant_aa": 0, "global": 0}
    for f in range(N_FOLDS):
        tr, te = S[S[fold_col] != f], S[S[fold_col] == f]
        pair = tr.groupby(["wt", "mt"]).score.mean(); mta = tr.groupby("mt").score.mean(); g = tr.score.mean()
        p = pd.Series(list(zip(te.wt, te.mt)), index=te.index).map(pair.to_dict()); lvl = np.where(p.notna(), "pair", "")
        m2 = te.mt.map(mta); use2 = p.isna() & m2.notna(); p = p.fillna(m2); lvl = np.where(use2, "mutant_aa", lvl)
        use3 = p.isna(); p = p.fillna(g); lvl = np.where(use3, "global", lvl)
        for k in fb: fb[k] += int((lvl == k).sum())
        pred[te.index] = p.values
    assert not np.isnan(pred).any(); return pred, fb

def b1_predict(S):
    B = substitution_matrices.load("BLOSUM62"); return np.array([B[w][m] for w, m in zip(S.wt, S.mt)], float)
def b2_predict(S):
    return ((1 - S.rsa) * (S.mt.map(KD) - S.wt.map(KD))).values
def random_predict(S): return np.random.default_rng(TIE_SEED).random(len(S))
def posmean_predict(S, b0):
    """Regime A only: mean score of the other training-fold variants at the same (domain, position); fallback B0."""
    pred = b0.copy(); key = S.DMS_filename + "|" + S.position.astype(str)
    for f in range(N_FOLDS):
        tr = S.fold_A != f; te = (S.fold_A == f).values
        g = S[tr].groupby(key[tr]).score.mean(); p = key[te].map(g)
        pred[te] = np.where(p.notna(), p, b0[te])
    return pred

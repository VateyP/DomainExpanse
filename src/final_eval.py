"""Day 7 only: score M1 and M2 on the sealed held-out set, ONCE. The only script allowed to join the sealed identifiers to scores. Written 2026-12-13 (plan section 6k); NOT RUN on the sealed set.

What:    the sealed file holds identifiers only (domain, position, mutant, regime A, B or C). This script joins them to the measured scores (data/processed/single_substitutions.csv.gz) and to the
         near-assay-limit flags (variant_flags.csv), and for each model (M1, M2), each sealed regime (A, B, C) and each subset (all variants, unflagged) computes the per-domain Spearman rho and the
         top-10% recall with the definitions of src/baseline_metrics.py (tie-break key from TIE_SEED): per domain, then the mean and sd across the domains of that sealed regime. The prediction used for a
         sealed variant is the column of its regime (prediction_A, prediction_B, prediction_C_primary for regime C), from src/predict_sealed.py. The one Mainly Beta domain of sealed C (SAV1_MOUSE) is
         also reported on its own, and sealed C is also summarised without it (descriptive; fixed in plan 6k before any score). One scoring run covers BOTH models; there is no second run.
         It does NOT import src/no_sealed.py or src/baselines.py (the guard would block it) and nothing else may import it (the guard blocks the import in guarded processes).
Safeguards: without --confirm it reads nothing and exits 2. With --confirm it first checks the sealed file's SHA-256 against config.SEALED_SHA256_FROZEN, refuses if a completed run is already in the run log,
         then APPENDS a START line to results/final_eval_runs.log (time, argv, sealed hash, hashes of both prediction files). All scoring happens in memory; only then are both output files written to
         temporary names and renamed into place, and only after both renames is the DONE line appended (and flushed to disk). The one-run guard looks for the DONE line ONLY, so a crash at any earlier point
         (join, scoring, writing a temporary file) leaves no final output and no DONE line and does not trip the guard; a crash between the two renames leaves one output file but no DONE line, and a rerun
         then recomputes and overwrites both (the computation is deterministic). The log is append-only by convention.
         --self-test runs everything on synthetic data in a temporary folder (every path is redirected there; the real sealed file, scores and run log are never opened) and exits 0 or 1. With
         --self-test --format-file PRED.csv --format-ids IDS.csv it also checks that a predictions file written by `predict_sealed.py --dev-check` has the layout this script reads (no sealed file involved).
Inputs:  data/processed/sealed_heldout.csv (identifiers), single_substitutions.csv.gz (scores), variant_flags.csv (near_limit),
         --predictions-m1 and --predictions-m2: results/sealed_predictions_m1.csv and _m2.csv (columns domain, mutant, prediction_A, prediction_B, prediction_C_primary; one row per sealed variant, nothing else)
Outputs: results/final_eval_sealed.csv (model, subset, regime, domain, n, rho, recall), results/final_eval_summary.csv (model, subset, regime, domains, variants, rho_undefined, rho_mean, rho_sd, rho_median,
         recall_mean, recall_sd), results/final_eval_runs.log
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/final_eval.py --predictions-m1 results/sealed_predictions_m1.csv --predictions-m2 results/sealed_predictions_m2.csv --confirm
Test:    /opt/anaconda3/envs/domainexpanse/bin/python -I src/final_eval.py --self-test
"""
import argparse, datetime, hashlib, math, os, pathlib, sys, tempfile
import numpy as np, pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

ID_COLS = ["domain", "position", "mutant", "regime"]
PRED_COL = {"A": "prediction_A", "B": "prediction_B", "C": "prediction_C_primary"}
BETA_DOMAIN = "SAV1_MOUSE"                      # the one Mainly Beta domain of sealed C (plan section 6f)
CFG = dict(sealed=PROCESSED / "sealed_heldout.csv", run_log=RESULTS / "final_eval_runs.log", singles=PROCESSED / "single_substitutions.csv.gz", flags=VARIANT_FLAGS_FILE,
           out_sealed=RESULTS / "final_eval_sealed.csv", out_summary=RESULTS / "final_eval_summary.csv", frozen_hash=SEALED_SHA256_FROZEN, fault=None)


def sha(path): return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def join_scores(ids, scores):
    """ids: domain, position, mutant, regime. scores: domain, mutant, DMS_score, near_limit. One row per identifier; fails loudly otherwise."""
    assert list(ids.columns) == ID_COLS, f"sealed file columns are {list(ids.columns)}"
    assert not ids.duplicated(["domain", "mutant"]).any(), "duplicated identifiers"
    assert (ids.position.astype(str) == ids.mutant.str[1:-1]).all(), "position does not match the mutant"
    assert set(ids.regime) == set(PRED_COL), f"unexpected sealed regimes {set(ids.regime)}"
    J = ids.merge(scores, on=["domain", "mutant"], how="left", validate="1:1")
    assert J.DMS_score.notna().all(), "an identifier has no measured score"; assert J.near_limit.notna().all(), "an identifier has no flag"
    J["near_limit"] = J.near_limit.astype(bool)
    return J.sort_values(["domain", "mutant"], kind="stable").reset_index(drop=True)


def attach_predictions(J, P, name):
    """P: domain, mutant, prediction_A, prediction_B, prediction_C_primary, one row per sealed variant. Adds column `pred_<name>` = the column of each variant's regime."""
    assert set(PRED_COL.values()) <= set(P.columns) and not P.duplicated(["domain", "mutant"]).any() and P[list(PRED_COL.values())].notna().all().all(), f"{name}: predictions file malformed"
    assert len(P) == len(J), f"{name}: predictions has {len(P)} rows, the sealed set has {len(J)}"
    M = J[["domain", "mutant", "regime"]].merge(P, on=["domain", "mutant"], how="left", validate="1:1"); assert M[list(PRED_COL.values())].notna().all().all(), f"{name}: a sealed variant has no prediction"
    J[f"pred_{name}"] = np.select([M.regime == r for r in PRED_COL], [M[c] for c in PRED_COL.values()]); return J


def per_domain(J, pred_col, perm, mask):
    out = []
    for (reg, dom), g in J[mask].groupby(["regime", "domain"], sort=True):
        y = g.DMS_score.values; p = g[pred_col].values; n = len(y); key = perm[g.index.values]
        rho = spearmanr(p, y)[0] if (n >= 3 and np.ptp(p) > 0) else np.nan
        k = math.ceil(TOPK_FRAC * n); top_p = set(np.lexsort((key, -p))[:k]); top_y = set(np.argsort(-y, kind="stable")[:k])
        out.append(dict(regime=reg, domain=dom, n=n, rho=rho, recall=len(top_p & top_y) / k))
    return pd.DataFrame(out)


def summarise(D):
    return D.groupby("regime").agg(domains=("domain", "size"), variants=("n", "sum"), rho_undefined=("rho", lambda x: int(x.isna().sum())), rho_mean=("rho", "mean"), rho_sd=("rho", lambda x: x.std(ddof=1)),
                                   rho_median=("rho", "median"), recall_mean=("recall", "mean"), recall_sd=("recall", lambda x: x.std(ddof=1))).reset_index()


def score_all(J, models):
    perm = np.random.default_rng(TIE_SEED).permutation(len(J)); dom_rows, sum_rows = [], []
    for name in models:
        for sub, mask in (("all", np.ones(len(J), bool)), ("unflagged", ~J.near_limit.values)):
            D = per_domain(J, f"pred_{name}", perm, mask); D.insert(0, "subset", sub); D.insert(0, "model", name); dom_rows.append(D)
            R = summarise(D); R.insert(0, "subset", sub); R.insert(0, "model", name); sum_rows.append(R)
            Cx = D[(D.regime == "C") & (D.domain != BETA_DOMAIN)]
            if len(Cx): R2 = summarise(Cx.assign(regime=f"C excl. {BETA_DOMAIN} (descriptive)")); R2.insert(0, "subset", sub); R2.insert(0, "model", name); sum_rows.append(R2)
    return pd.concat(dom_rows, ignore_index=True), pd.concat(sum_rows, ignore_index=True)


def write_outputs(cfg, D, R):
    """Both files go to temporary names first and are renamed into place only after both were written; temporary files are always removed. cfg['fault'] is for the self-test only."""
    pairs = []
    try:
        for i, (df, path) in enumerate(((D, cfg["out_sealed"]), (R, cfg["out_summary"]))):
            tmp = pathlib.Path(str(path) + ".tmp"); pairs.append((tmp, path))
            if cfg.get("fault") == "second_temp" and i == 1: raise RuntimeError("injected fault: while writing the second temporary file")
            df.to_csv(tmp, index=False)
        for i, (tmp, path) in enumerate(pairs):
            if cfg.get("fault") == "between_renames" and i == 1: raise RuntimeError("injected fault: between the two renames")
            os.replace(tmp, path)
    finally:
        for tmp, _ in pairs: tmp.unlink(missing_ok=True)


def log_line(cfg, text, flush_to_disk=False):
    with open(cfg["run_log"], "a") as f:
        f.write(text + "\n"); f.flush()
        if flush_to_disk: os.fsync(f.fileno())


def run(argv, cfg):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("--predictions-m1"); ap.add_argument("--predictions-m2"); ap.add_argument("--confirm", action="store_true")
    a = ap.parse_args(argv)
    if not a.confirm:
        print("DRY RUN: --confirm not given. Nothing was read and nothing was written. The sealed set is scored once, for both models; pass --confirm, --predictions-m1 and --predictions-m2 to do it."); return 2
    if not (a.predictions_m1 and a.predictions_m2): print("--predictions-m1 and --predictions-m2 are both required with --confirm"); return 2
    log = pathlib.Path(cfg["run_log"]); text = log.read_text() if log.exists() else ""
    if " DONE " in text: print("REFUSED: the run log already holds a completed run; the sealed set is scored once."); return 3
    hs = sha(cfg["sealed"])
    if hs != cfg["frozen_hash"]: print(f"REFUSED: the sealed file's sha256 {hs} differs from the frozen value in config.py"); return 3
    now = lambda: datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"); p1, p2 = sha(a.predictions_m1), sha(a.predictions_m2)
    if " START " in text: print("NOTE: the run log holds an earlier START without DONE (an incomplete run); this run recomputes everything and overwrites any partial output.")
    log_line(cfg, f"{now()} START sealed_sha256={hs} predictions_m1={a.predictions_m1} sha256={p1} predictions_m2={a.predictions_m2} sha256={p2} argv={' '.join(argv)}", flush_to_disk=True)
    ids = pd.read_csv(cfg["sealed"])
    S = pd.read_csv(cfg["singles"], usecols=["DMS_filename", "mutant", "DMS_score"]); S["domain"] = S.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True)
    Fl = pd.read_csv(cfg["flags"], usecols=["DMS_filename", "mutant", "near_limit"]); S = S.merge(Fl, on=["DMS_filename", "mutant"], how="left", validate="1:1")
    J = join_scores(ids, S[["domain", "mutant", "DMS_score", "near_limit"]])
    if cfg.get("beta_check", True): assert BETA_DOMAIN in set(J[J.regime == "C"].domain)
    J = attach_predictions(J, pd.read_csv(a.predictions_m1), "M1"); J = attach_predictions(J, pd.read_csv(a.predictions_m2), "M2")
    if cfg.get("fault") == "scoring": raise RuntimeError("injected fault: during scoring")
    D, R = score_all(J, ["M1", "M2"]); write_outputs(cfg, D, R)
    log_line(cfg, f"{now()} DONE output_sha256={sha(cfg['out_sealed'])} summary_sha256={sha(cfg['out_summary'])}", flush_to_disk=True)
    pd.set_option("display.width", 220); print(R.round(4).to_string(index=False)); return 0


def self_test(format_file=None, format_ids=None):
    """Everything on synthetic data in a temporary folder; every path in CFG is redirected there. Returns 0 if every check passes."""
    res = []
    def check(name, ok, note=""): res.append((name, bool(ok))); print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({note})" if note else ""))
    rng = np.random.default_rng(0)
    with tempfile.TemporaryDirectory(prefix="final_eval_selftest_") as td:
        td = pathlib.Path(td)

        def make_world(sub):
            w = td / sub; w.mkdir(); rows, sc, fl = [], [], []
            for d, r in (("D1", "C"), ("SAV1_MOUSE", "C"), ("D2", "A"), ("D3", "B")):
                for i in range(40):
                    m = f"A{i + 1}C"; rows.append(dict(domain=d, position=i + 1, mutant=m, regime=r)); fn = f"{d}_{ASSAY_TAG}_1XYZ.csv"
                    sc.append(dict(DMS_filename=fn, mutant=m, DMS_score=float(rng.normal()))); fl.append(dict(DMS_filename=fn, mutant=m, near_limit=bool(i % 10 == 0)))
            ids = pd.DataFrame(rows); S = pd.DataFrame(sc); S["domain"] = S.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True)
            ids.to_csv(w / "sealed.csv", index=False); S[["DMS_filename", "mutant", "DMS_score"]].to_csv(w / "singles.csv.gz", index=False); pd.DataFrame(fl).to_csv(w / "flags.csv", index=False)
            sy = S.set_index(["domain", "mutant"]).DMS_score
            base = ids[["domain", "mutant"]].assign(y=[sy[(d, m)] for d, m in zip(ids.domain, ids.mutant)])
            m1 = base[["domain", "mutant"]].assign(prediction_A=base.y, prediction_B=-base.y, prediction_C_primary=base.y)            # right in A and C, reversed in B
            m2 = base[["domain", "mutant"]].assign(prediction_A=-base.y, prediction_B=base.y, prediction_C_primary=-base.y)           # reversed in A and C, right in B
            m1.to_csv(w / "m1.csv", index=False); m2.to_csv(w / "m2.csv", index=False)
            cfg = dict(sealed=w / "sealed.csv", run_log=w / "runs.log", singles=w / "singles.csv.gz", flags=w / "flags.csv", out_sealed=w / "out_sealed.csv", out_summary=w / "out_summary.csv", frozen_hash=sha(w / "sealed.csv"), fault=None)
            assert all(str(pathlib.Path(v)).startswith(str(td)) for k, v in cfg.items() if k not in ("fault", "frozen_hash")), "a self-test path points outside the temporary folder"
            return w, cfg, ["--predictions-m1", str(w / "m1.csv"), "--predictions-m2", str(w / "m2.csv")]

        print("1. refusal without --confirm")
        w, cfg, pa = make_world("w1"); cfg_missing = dict(cfg, sealed=w / "does_not_exist.csv")                       # a missing sealed path proves nothing was read
        rc = run(pa, cfg_missing); check("no --confirm: exit code 2, sealed path never touched, no run log, no output", rc == 2 and not cfg["run_log"].exists() and not cfg["out_sealed"].exists() and not cfg["out_summary"].exists())
        print("2. refusal on a wrong sealed hash")
        rc = run(pa + ["--confirm"], dict(cfg, frozen_hash="0" * 64)); check("wrong hash: exit code 3, no START line, no output", rc == 3 and not cfg["run_log"].exists() and not cfg["out_sealed"].exists())
        print("3. a complete run, then refusal after a completed run")
        rc = run(pa + ["--confirm"], cfg); log1 = cfg["run_log"].read_text(); o1 = (sha(cfg["out_sealed"]), sha(cfg["out_summary"]))
        check("run with the right hash: exit code 0, START then DONE in the log, both outputs written", rc == 0 and " START " in log1 and " DONE " in log1 and log1.index(" START ") < log1.index(" DONE "))
        check("START line carries the sealed hash and both predictions hashes", f"sealed_sha256={cfg['frozen_hash']}" in log1 and sha(w / "m1.csv") in log1 and sha(w / "m2.csv") in log1)
        rc = run(pa + ["--confirm"], cfg); check("second run: exit code 3, log and outputs unchanged", rc == 3 and cfg["run_log"].read_text() == log1 and (sha(cfg["out_sealed"]), sha(cfg["out_summary"])) == o1)
        print("4. per-regime prediction column and hand-computed values (end-to-end result files)")
        R = pd.read_csv(cfg["out_summary"]); g = lambda m, r, s="all": R[(R.model == m) & (R.regime == r) & (R["subset"] == s)].iloc[0]
        ok = all(np.isclose(g("M1", r).rho_mean, v) and np.isclose(g("M2", r).rho_mean, -v) for r, v in (("A", 1), ("B", -1), ("C", 1)))
        check("M1 uses prediction_A for A (+1), prediction_B for B (-1), prediction_C_primary for C (+1); M2 the mirror image", ok)
        check("domains and variants per regime: A 1 domain 40, B 1 domain 40, C 2 domains 80", all((g("M1", r).domains, g("M1", r).variants) == v for r, v in (("A", (1, 40)), ("B", (1, 40)), ("C", (2, 80)))))
        check("unflagged subset drops the 4 flagged variants of each domain (A: 36 variants)", g("M1", "A", "unflagged").variants == 36 and g("M1", "C", "unflagged").variants == 72)
        check("sealed C also summarised without SAV1_MOUSE (1 domain, 40 variants)", (R.regime == f"C excl. {BETA_DOMAIN} (descriptive)").sum() == 4 and g("M1", f"C excl. {BETA_DOMAIN} (descriptive)").domains == 1)
        # toy cases computed by hand
        n5 = pd.DataFrame(dict(regime="A", domain="T5", DMS_score=[1., 2., 3., 4., 5.], p=[1., 3., 2., 5., 4.])); r5 = per_domain(n5, "p", np.arange(5), np.ones(5, bool)).iloc[0]
        # ranks of p = ranks of y except swaps (2,3) and (4,5): d = 0, 1, -1, 1, -1, sum d^2 = 4, rho = 1 - 6*4/(5*24) = 0.8; k = ceil(0.5) = 1; top predicted = variant 4 (score 4), top measured = variant 5 -> recall 0
        check("toy case, 5 variants: rho = 1 - 6*4/(5*24) = 0.8 and top-1 recall = 0 by hand", np.isclose(r5.rho, 0.8) and r5.recall == 0.0, f"computed rho {r5.rho:.6f}, recall {r5.recall}")
        n20 = pd.DataFrame(dict(regime="A", domain="T20", DMS_score=np.arange(1., 21.), p=np.r_[2., 1., np.arange(3., 21.)])); r20 = per_domain(n20, "p", np.arange(20), np.ones(20, bool)).iloc[0]
        # the two lowest are swapped: sum d^2 = 2, rho = 1 - 6*2/(20*399) = 0.998496; k = 2 and the top two are the same variants -> recall 1
        check("toy case, 20 variants: rho = 1 - 12/7980 = 0.998496 and top-2 recall = 1 by hand", np.isclose(r20.rho, 1 - 12 / 7980) and r20.recall == 1.0, f"computed rho {r20.rho:.6f}, recall {r20.recall}")
        n3 = pd.DataFrame(dict(regime="A", domain="TC", DMS_score=[1., 2., 3.], p=[5., 5., 5.])); r3 = per_domain(n3, "p", np.arange(3), np.ones(3, bool)).iloc[0]
        check("constant predictions give an undefined rho (NaN), not a number", np.isnan(r3.rho))
        print("5. broken inputs are caught")
        w, cfg, pa = make_world("w5"); ids = pd.read_csv(cfg["sealed"]); S = pd.read_csv(cfg["singles"]); S["domain"] = S.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True); S["near_limit"] = False; sc = S[["domain", "mutant", "DMS_score", "near_limit"]]
        def caught(fn):
            try: fn(); return False
            except AssertionError: return True
        J = join_scores(ids, sc); good = pd.read_csv(w / "m1.csv")
        check("an identifier without a score is caught", caught(lambda: join_scores(ids, sc.iloc[:-1])))
        check("a duplicated identifier is caught", caught(lambda: join_scores(pd.concat([ids, ids.iloc[:1]]), sc)))
        check("a predictions file with a missing row is caught", caught(lambda: attach_predictions(J.copy(), good.iloc[:-1], "x")))
        check("a predictions file with a missing value is caught", caught(lambda: attach_predictions(J.copy(), good.assign(prediction_B=np.nan), "x")))
        check("a predictions file without a regime column is caught", caught(lambda: attach_predictions(J.copy(), good.drop(columns=["prediction_C_primary"]), "x")))
        print("6. a crash partway through leaves nothing that trips the one-run guard")
        w, cfg, pa = make_world("w6a"); c = dict(cfg, fault="scoring")
        try: run(pa + ["--confirm"], c); crashed = False
        except RuntimeError: crashed = True
        t = cfg["run_log"].read_text(); check("crash during scoring: START in the log, no DONE, no output file", crashed and " START " in t and " DONE " not in t and not cfg["out_sealed"].exists() and not cfg["out_summary"].exists())
        rc = run(pa + ["--confirm"], cfg); check("rerun after it: runs to the end (exit 0), DONE written, both outputs present", rc == 0 and " DONE " in cfg["run_log"].read_text() and cfg["out_sealed"].exists() and cfg["out_summary"].exists())
        w, cfg, pa = make_world("w6b"); c = dict(cfg, fault="second_temp")
        try: run(pa + ["--confirm"], c); crashed = False
        except RuntimeError: crashed = True
        left = sorted(p.name for p in w.iterdir() if p.name.endswith(".tmp") or p.name.startswith("out_")); check("crash while writing the second temporary file: no final output, no temporary file left, no DONE", crashed and left == [] and " DONE " not in cfg["run_log"].read_text(), f"files with out_ or .tmp: {left}")
        rc = run(pa + ["--confirm"], cfg); check("rerun after it: exit 0 and DONE written", rc == 0 and " DONE " in cfg["run_log"].read_text())
        w, cfg, pa = make_world("w6c"); c = dict(cfg, fault="between_renames")
        try: run(pa + ["--confirm"], c); crashed = False
        except RuntimeError: crashed = True
        left = sorted(p.name for p in w.iterdir() if p.name.endswith(".tmp") or p.name.startswith("out_")); check("crash between the two renames: one output file exists, no temporary file left, still no DONE (guard not tripped)", crashed and left == ["out_sealed.csv"] and " DONE " not in cfg["run_log"].read_text(), f"files with out_ or .tmp: {left}")
        rc = run(pa + ["--confirm"], cfg); check("rerun after it: exit 0, both outputs rewritten, DONE written; a further run is then refused", rc == 0 and cfg["out_summary"].exists() and " DONE " in cfg["run_log"].read_text() and run(pa + ["--confirm"], cfg) == 3)
        if format_file:
            print("7. layout of a predictions file written by predict_sealed.py --dev-check, against what this script reads")
            P = pd.read_csv(format_file); I = pd.read_csv(format_ids); want = ["domain", "mutant"] + list(PRED_COL.values())
            check("columns are exactly domain, mutant, prediction_A, prediction_B, prediction_C_primary, in this order", list(P.columns) == want, f"found {list(P.columns)}")
            check("the identifier file has the sealed layout (domain, position, mutant, regime)", list(I.columns) == ID_COLS, f"found {list(I.columns)}")
            Jf = I.assign(DMS_score=0.0, near_limit=False); ok = True; note = ""
            try: Jf = attach_predictions(Jf, P, "dev")
            except AssertionError as e: ok = False; note = str(e)
            check("attach_predictions accepts the file (one row per identifier, no missing value, no duplicates)", ok, note)
            if ok:
                M = I[["domain", "mutant", "regime"]].merge(P, on=["domain", "mutant"], validate="1:1"); exp = np.select([M.regime == r for r in PRED_COL], [M[c] for c in PRED_COL.values()])
                check("the column chosen for each row is the column of its regime", np.allclose(Jf.pred_dev.values, exp))
                check("the numeric columns are finite and the domain names match the scores table's names (no DMS file suffix)", np.isfinite(P[list(PRED_COL.values())].values).all() and not P.domain.str.contains(ASSAY_TAG).any())
    bad = [n for n, ok in res if not ok]; print(f"\nself-test: {len(res) - len(bad)} of {len(res)} checks passed" + (f"; FAILED: {bad}" if bad else "")); return 0 if not bad else 1


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--self-test" in argv:
        ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--format-file"); ap.add_argument("--format-ids"); a = ap.parse_args(argv)
        return self_test(a.format_file, a.format_ids)
    return run(argv, CFG)


if __name__ == "__main__":
    sys.exit(main())

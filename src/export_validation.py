"""Day 11 step 10: write viewer/data/validation.json, the numbers of the viewer's validation panel. Nothing is modelled, scored, refitted or changed; no sealed score is computed (the saved final_eval results are only read); the sealed identifier file is not opened (guard in no_sealed.py).
What:    copies SAVED numbers, with their source, into one file:
         dev (nested, out-of-fold) regimes A, B, C primary for M1, M2, B0, B1, B2, all variants: rho_mean and rho_sd (across the 56 domains), recall_mean and recall_sd, domains; the spread over the 5 outer folds (min, max and the 5 values of the fold mean rho);
         for M1 and M2 the sd over the 3 seeds of the mean rho; the leakage gap A minus C primary with its paired bootstrap over domains (lo, hi) for the five methods;
         sealed (scored once) regimes A, B, C for M1 and M2: rho_mean, rho_sd across domains, recall_mean, recall_sd, domains, variants; NO baselines, NO gap and NO seed or fold spread exist for the sealed set and none is made here;
         per-domain rho and top-10% recall (dev: m1_per_domain.csv, m2_per_domain.csv, regime C_primary; sealed: final_eval_sealed.csv, regime C);
         the nearest-training-domain identity table and summary (results/nearest_identity.csv, nearest_identity_summary.csv, written by src/nearest_identity.py), and the counts of domains and variants per C-primary fold;
         step 11: the shuffled reference for the nearest identity, a MAXIMUM over n training domains (identity.null_max: summary per n and definition, and per domain the number and fraction of the 10,000 null maxima at or above the observed nearest identity), copied from results/nearest_identity_null_summary.csv and nearest_identity_null_domains.csv.
Checks that stop the script: the gap equals rho_mean(A) minus rho_mean(C_primary) of the metrics files (1e-9) for all five methods; the fold min and max equal results/model_comparison.csv; the fold counts add up to the 54,546 development variants and 56 domains;
         the sealed counts equal results/sealed_summary.csv (A 2,000, B 2,035, C 7,306 variants); B1 and B2 have an identical rho in every regime (no fitted parameters) and a gap of exactly 0; the identity files exist; the null tables cover the same 64 domains and the same n values as nearest_identity.csv and the null counts agree with the nearest identity. --self-test damages one saved gap and must be caught.
Inputs:  results/m1_metrics.csv, m2_metrics.csv, baselines_metrics.csv, m1_folds.csv, m2_folds.csv, baselines_folds.csv, m1_seed_spread.csv, m2_seed_spread.csv, m1_leakage_gap.csv, m2_leakage_gap.csv, baselines_leakage_gap.csv, model_comparison.csv, final_eval_summary.csv,
         final_eval_sealed.csv, sealed_summary.csv, m1_per_domain.csv, m2_per_domain.csv, dev_fold_table.csv, nearest_identity.csv, nearest_identity_summary.csv, nearest_identity_null_summary.csv, nearest_identity_null_domains.csv (step 11, src/nearest_identity_null.py).
Outputs: viewer/data/validation.json, results/logs/export_validation.txt (the printout, with every number needed for the Log).
Usage:   python -I src/export_validation.py
         python -I src/export_validation.py --self-test"""
import sys, pathlib, json, argparse, datetime
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import numpy as np, pandas as pd
import no_sealed; no_sealed.install()

VIEWER = ROOT / "viewer"; OUT = VIEWER / "data" / "validation.json"
METHODS = [("M1", "M1"), ("M2", "M2"), ("B0", "B0 pair mean"), ("B1", "B1 BLOSUM62"), ("B2", "B2 burial x dHyd")]; REG = [("A", "A"), ("B", "B"), ("C", "C_primary")]
R = lambda f: pd.read_csv(RESULTS / f)

def build(damage=False, say=print):
    met = {"M1": R("m1_metrics.csv"), "M2": R("m2_metrics.csv"), "B": R("baselines_metrics.csv")}
    fold = {"M1": R("m1_folds.csv"), "M2": R("m2_folds.csv"), "B": R("baselines_folds.csv")}; seed = {"M1": R("m1_seed_spread.csv"), "M2": R("m2_seed_spread.csv")}
    gapf = {"M1": R("m1_leakage_gap.csv"), "M2": R("m2_leakage_gap.csv"), "B": R("baselines_leakage_gap.csv")}; mc = R("model_comparison.csv"); errs = []
    cells = {}; gap = {}
    for mid, name in METHODS:
        m = met[mid][(met[mid].method == name)] if mid in ("M1", "M2") else met["B"][met["B"].method == name]; m = m[m.subset == "all"]
        f = fold[mid] if mid in ("M1", "M2") else fold["B"][fold["B"].method == name]; cells[mid] = {}
        for rg, rs in REG:
            r = m[m.regime == rs]; assert len(r) == 1, (mid, rg); r = r.iloc[0]; ff = f[f.regime == rs].sort_values("outer_fold"); assert len(ff) == 5, (mid, rg, len(ff))
            c = dict(rho_mean=float(r.rho_mean), rho_sd=float(r.rho_sd), recall_mean=float(r.recall_mean), recall_sd=float(r.recall_sd), domains=int(r.domains), fold_rho=[float(x) for x in ff.rho_mean], fold_recall=[float(x) for x in ff.recall_mean],
                     fold_min=float(ff.rho_mean.min()), fold_max=float(ff.rho_mean.max()))
            if mid in ("M1", "M2"):
                s = seed[mid][seed[mid].regime == rs]; assert len(s) == 1; c.update(seed_sd=float(s.iloc[0].rho_mean_sd_over_seeds), seeds=int(s.iloc[0].seeds))
            else: c.update(seed_sd=None, seeds=None)
            cells[mid][rg] = c
        row = mc[mc.model == (mid if mid in ("M1", "M2") else mid)]; assert len(row) == 1, mid; row = row.iloc[0]
        for rg, rs in (("A", "A"), ("C", "C_primary")):
            if abs(row[f"fold_rho_min_{rs}"] - cells[mid][rg]["fold_min"]) > 1e-12 or abs(row[f"fold_rho_max_{rs}"] - cells[mid][rg]["fold_max"]) > 1e-12: errs.append(f"{mid} {rg}: fold min/max differ from model_comparison.csv")
        g = (gapf[mid] if mid in ("M1", "M2") else gapf["B"][gapf["B"].method == name]); g = g[g.subset == "all"]; assert len(g) == 1, mid; g = g.iloc[0]
        gap[mid] = dict(gap=float(g.gap) + (0.01 if damage and mid == "M1" else 0), lo=float(g.lo), hi=float(g.hi))
        d = cells[mid]["A"]["rho_mean"] - cells[mid]["C"]["rho_mean"]
        if abs(d - gap[mid]["gap"]) > 1e-9: errs.append(f"{mid}: saved gap {gap[mid]['gap']:.6f} != rho(A) - rho(C primary) = {d:.6f}")
    for mid in ("B1", "B2"):
        if len({cells[mid][r]["rho_mean"] for r in "ABC"}) != 1 or gap[mid] != dict(gap=0.0, lo=0.0, hi=0.0): errs.append(f"{mid}: rho not identical in the three regimes or gap not exactly 0")
    fe = R("final_eval_summary.csv"); ss = R("sealed_summary.csv").set_index("regime"); sealed = {}
    for m in ("M1", "M2"):
        sealed[m] = {}
        for rg in "ABC":
            r = fe[(fe.model == m) & (fe.subset == "all") & (fe.regime == rg)]; assert len(r) == 1; r = r.iloc[0]
            if int(r.variants) != int(ss.loc[rg, "variants"]): errs.append(f"sealed {m} {rg}: variants {int(r.variants)} != sealed_summary.csv {int(ss.loc[rg, 'variants'])}")
            sealed[m][rg] = dict(rho_mean=float(r.rho_mean), rho_sd=float(r.rho_sd), recall_mean=float(r.recall_mean), recall_sd=float(r.recall_sd), domains=int(r.domains), variants=int(r.variants))
    pdm = {}
    for k, M in (("m1", "M1"), ("m2", "M2")):
        d = R(f"{k}_per_domain.csv"); d = d[(d.regime == "C_primary") & (d.subset == "all")]
        for r in d.itertuples(): pdm.setdefault(r.domain, {})[M] = dict(rho=float(r.rho), recall=float(r.recall), n=int(r.n))
    s = R("final_eval_sealed.csv"); s = s[(s.regime == "C") & (s.subset == "all")]
    for r in s.itertuples(): pdm.setdefault(r.domain, {})[r.model] = dict(rho=float(r.rho), recall=float(r.recall), n=int(r.n))
    if len(pdm) != 64 or any(set(v) != {"M1", "M2"} for v in pdm.values()): errs.append("per-domain rho: not 64 domains with both models")
    ft = R("dev_fold_table.csv"); ft = ft[ft.regime == "C_primary"].sort_values("fold"); folds = [dict(fold=int(r.fold), domains=int(r.domains), variants=int(r.variants)) for r in ft.itertuples()]
    if sum(f["domains"] for f in folds) != 56 or sum(f["variants"] for f in folds) != int(ss.loc["development", "variants"]): errs.append("fold counts do not add up to 56 domains and the development variants of sealed_summary.csv")
    ni = R("nearest_identity.csv"); nis = R("nearest_identity_summary.csv")
    ident = dict(rows=[{k: (None if pd.isna(v) else (int(v) if k in ("fold", "n_training_domains", "ties_for_nearest_id_short") else v)) for k, v in r.items()} for r in ni.to_dict("records")], summary=[{k: (None if pd.isna(v) else v) for k, v in r.items()} for r in nis.to_dict("records")])
    nn = R("nearest_identity_null_summary.csv"); nd = R("nearest_identity_null_domains.csv")
    if sorted(nd.domain) != sorted(ni.domain) or any(int(nd.set_index("domain").n_training[r.domain]) != int(r.n_training_domains) for r in ni.itertuples()): errs.append("nearest_identity_null_domains.csv does not match nearest_identity.csv (domains or n_training)")
    if sorted(nn.n_training.unique()) != sorted(int(n) for n in ni.n_training_domains.unique()) or set(nn.draws) != {10000}: errs.append("nearest_identity_null_summary.csv: n values or draws do not match")
    for r in nd.itertuples():
        if abs(r.frac_null_ge_observed_id_short - r.null_ge_observed_id_short / 10000) > 1e-12 or abs(r.observed_id_short - float(ni.set_index("domain").nearest_id_short[r.domain])) > 1e-12: errs.append(f"{r.domain}: null table does not agree with nearest_identity.csv")
    ident["null_max"] = dict(draws=10000, seed=NEAREST_NULL_SEED, summary=[{k: (int(v) if k in ("n_training", "draws", "n_domains") else v) for k, v in r.items()} for r in nn.to_dict("records")], rows=[{k: (int(v) if k.startswith("null_ge") or k == "n_training" else v) for k, v in r.items()} for r in nd.to_dict("records")])
    if errs:
        for e in errs: say("STOP: " + e)
        raise SystemExit(f"{len(errs)} inconsistency(ies): nothing written")
    return dict(schema_version="1", built_by="src/export_validation.py", export_date=datetime.date.today().isoformat(), n_bootstrap=N_BOOTSTRAP, methods=[dict(id=i, label=n) for i, n in METHODS], regimes=["A", "B", "C"],
                dev=dict(cells=cells, gap=gap), sealed=dict(cells=sealed, development_variants=int(ss.loc["development", "variants"]), sealed_variants_total=int(ss.loc["total sealed", "variants"])), per_domain=pdm,
                counts=dict(dev_folds=folds, dev_domains=56, dev_variants=int(ss.loc["development", "variants"]), sealed_domains=int(ss.loc["C", "domains"]), sealed_C_variants=int(ss.loc["C", "variants"])), identity=ident,
                sources=dict(dev_metrics="results/m1_metrics.csv, m2_metrics.csv, baselines_metrics.csv (regime A, B, C_primary; subset all)", folds="results/m1_folds.csv, m2_folds.csv, baselines_folds.csv (rho_mean per outer fold)", seeds="results/m1_seed_spread.csv, m2_seed_spread.csv (rho_mean_sd_over_seeds)",
                             gap="results/m1_leakage_gap.csv, m2_leakage_gap.csv, baselines_leakage_gap.csv (gap, lo, hi; subset all)", sealed="results/final_eval_summary.csv (subset all)", per_domain="results/m1_per_domain.csv, m2_per_domain.csv, final_eval_sealed.csv",
                             counts="results/dev_fold_table.csv, results/sealed_summary.csv", identity_null="results/nearest_identity_null_summary.csv, nearest_identity_null_domains.csv (src/nearest_identity_null.py; draws from results/null_identity.csv.gz)", identity="results/nearest_identity.csv, nearest_identity_summary.csv (src/nearest_identity.py; inputs data/processed/pairwise_identity.csv, dev_splits.csv, results/null_identity.csv.gz)"))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    if a.self_test:
        try: build(damage=True, say=say)
        except SystemExit as e: say(f"self-test: a damaged gap (M1 + 0.01) stopped the build ({e}) -> PASS"); raise SystemExit(0)
        say("self-test: FAIL"); raise SystemExit(1)
    d = build(say=say); OUT.write_text(json.dumps(d, separators=(",", ":"))); say(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size:,} bytes); every cross-check passed")
    say("\ndev (nested, out-of-fold), all variants: mean per-domain rho (sd across 56 domains) | fold range (5 outer folds) | seed sd (3 seeds) | top-10% recall")
    for m in d["dev"]["cells"]:
        for rg in "ABC":
            c = d["dev"]["cells"][m][rg]; say(f"  {m} {rg}: {c['rho_mean']:+.4f} ({c['rho_sd']:.4f}) | {c['fold_min']:+.4f} to {c['fold_max']:+.4f} | " + (f"{c['seed_sd']:.6f}" if c["seed_sd"] is not None else "none") + f" | {c['recall_mean']:.4f}")
    say("leakage gap A minus C primary (paired bootstrap over domains, " + str(N_BOOTSTRAP) + " resamples): " + "; ".join(f"{m} {g['gap']:+.4f} [{g['lo']:+.4f}, {g['hi']:+.4f}]" for m, g in d["dev"]["gap"].items()))
    say("sealed, scored once (spread across domains only): " + "; ".join(f"{m} {rg} {c['rho_mean']:+.4f} (sd {c['rho_sd']:.4f}; {c['domains']} domains, {c['variants']} variants; recall {c['recall_mean']:.4f})" for m, v in d["sealed"]["cells"].items() for rg, c in v.items()))
    say("counts: C-primary folds " + ", ".join(f"fold {f['fold']}: {f['domains']} domains {f['variants']} variants" for f in d["counts"]["dev_folds"]) + f"; sealed C: {d['counts']['sealed_domains']} domains, {d['counts']['sealed_C_variants']} variants")
    (RESULTS / "logs").mkdir(exist_ok=True); (RESULTS / "logs" / "export_validation.txt").write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

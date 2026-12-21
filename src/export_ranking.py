"""Day 10 step 9: write viewer/data/ranking.json, the numbers of the viewer's ranking panels that are not in the per-domain files. Nothing is modelled, scored, refitted or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    (1) the SAVED top-10% recall of every domain, for M1 and M2, on all variants and on unflagged variants, with the n and the k = ceil(TOPK_FRAC * n) of the saved run; these are read, not recomputed:
             development domains: results/m1_per_domain.csv and results/m2_per_domain.csv (regime C_primary, the regime the viewer shows);
             sealed domains: results/final_eval_sealed.csv (regime C: each sealed domain scored once, as a whole domain). The script only reads this saved file; it scores nothing.
         (2) the saved mean (and sd) over domains of that recall: results/m1_metrics.csv and results/m2_metrics.csv (regime C_primary; 56 development domains), results/final_eval_summary.csv (regime C; 8 sealed domains).
         (3) the global ranking lists: for the development (out-of-fold) set and for the sealed set SEPARATELY (never merged), for M1 and M2, with flagged variants included (all) and excluded (unflagged): the GLOBAL_ROWS variants with the highest predicted value, over the
             variants that the viewer shows, taken from the per-domain files viewer/data/<domain>.json (so a variant withheld for the sealed set can never appear). Order: predicted value, highest first; ties by domain id, position, amino acid.
         Checks that stop the script (no guessing): the saved n equals the number of shown variants (all and unflagged) for all 64 domains; recall * k is a whole number for every saved recall (so the k written here is the k of the saved run).
Inputs:  viewer/data/index.json and the 64 domain files, the saved result CSVs above, src/config.py (TOPK_FRAC).
Outputs: viewer/data/ranking.json, results/logs/export_ranking.txt (the printout).
Usage:   python -I src/export_ranking.py
         python -I src/export_ranking.py --self-test    (a damaged n must stop the build)"""
import sys, pathlib, json, math, argparse, datetime
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import pandas as pd
import no_sealed; no_sealed.install()

VIEWER = ROOT / "viewer"; OUT = VIEWER / "data" / "ranking.json"; GLOBAL_ROWS = 50; AAS = "ACDEFGHIKLMNPQRSTVWY"
SUBSETS = ("all", "unflagged"); MODELS = ("M1", "M2"); ROLES = ("dev_oof", "sealed_final")

def saved_recall(damage=False):
    """domain -> model -> subset -> dict(n, k, recall), from the saved files; and role -> model -> subset -> dict(domains, recall_mean, recall_sd)."""
    rec = {}; mean = {"dev_oof": {}, "sealed_final": {}}
    for m in MODELS:
        d = pd.read_csv(RESULTS / f"{m.lower()}_per_domain.csv"); d = d[d.regime == "C_primary"]
        s = pd.read_csv(RESULTS / "final_eval_sealed.csv"); s = s[(s.model == m) & (s.regime == "C")]
        for src in (d, s):
            for r in src.itertuples():
                n = int(r.n) + (1 if damage and r.domain == "RCRO_LAMBD" and r.subset == "all" and m == "M1" else 0)
                rec.setdefault(r.domain, {}).setdefault(m, {})[r.subset] = dict(n=n, k=math.ceil(TOPK_FRAC * n), recall=float(r.recall))
        mm = pd.read_csv(RESULTS / f"{m.lower()}_metrics.csv"); mm = mm[mm.regime == "C_primary"]
        ss = pd.read_csv(RESULTS / "final_eval_summary.csv"); ss = ss[(ss.model == m) & (ss.regime == "C")]
        for role, t in (("dev_oof", mm), ("sealed_final", ss)):
            mean[role][m] = {r.subset: dict(domains=int(r.domains), recall_mean=float(r.recall_mean), recall_sd=float(r.recall_sd)) for r in t.itertuples()}
    return rec, mean

def build(damage=False, say=print):
    idx = json.loads((VIEWER / "data" / "index.json").read_text())["domains"]; rec, mean = saved_recall(damage); errs = []
    rows = {r: {m: {s: [] for s in SUBSETS} for m in MODELS} for r in ROLES}; counts = {r: dict(domains=0, variants=0, unflagged=0) for r in ROLES}; out_recall = {}
    for e in idx:
        doc = json.loads((VIEWER / "data" / e["file"]).read_text()); V = doc["variants"]; role = e["split_role"]; dom = e["id"]
        n_all, n_unf = len(V), sum(not v["out_of_range"] for v in V); counts[role]["domains"] += 1; counts[role]["variants"] += n_all; counts[role]["unflagged"] += n_unf
        out_recall[dom] = rec[dom]
        for m in MODELS:
            for sub, want in (("all", n_all), ("unflagged", n_unf)):
                r = rec[dom][m][sub]
                if r["n"] != want: errs.append(f"{dom} {m} {sub}: saved n {r['n']} != shown variants {want}")
                x = r["recall"] * r["k"]
                if abs(x - round(x)) > 1e-9: errs.append(f"{dom} {m} {sub}: recall {r['recall']} * k {r['k']} = {x} is not a whole number")
            k = m.lower()
            for v in V:
                row = dict(domain=dom, mutant=v["mutant"], pos=v["pos"], mut_aa=v["mut_aa"], prediction=v[k + "_prediction"], ensemble_spread=v[k + "_ensemble_spread"], measured=v["measured"], flagged=bool(v["out_of_range"]), side=v["out_of_range_side"])
                rows[role][m]["all"].append(row)
                if not v["out_of_range"]: rows[role][m]["unflagged"].append(row)
    if errs:
        for x in errs[:20]: say("STOP: " + x)
        raise SystemExit(f"{len(errs)} inconsistency(ies) between the saved recall files and the shown variants: nothing written")
    key = lambda r: (-r["prediction"], r["domain"], r["pos"], AAS.index(r["mut_aa"]))
    top = {role: {m: {s: sorted(rows[role][m][s], key=key)[:GLOBAL_ROWS] for s in SUBSETS} for m in MODELS} for role in ROLES}
    for role in ROLES:
        for m in MODELS:
            for s in SUBSETS:
                for r in top[role][m][s]: r.pop("mut_aa", None)       # the same row object can be in both lists
    return dict(schema_version="1", built_by="src/export_ranking.py", export_date=datetime.date.today().isoformat(), topk_fraction=TOPK_FRAC, global_rows=GLOBAL_ROWS,
                recall_sources=dict(dev_oof="results/m1_per_domain.csv, results/m2_per_domain.csv, results/m1_metrics.csv, results/m2_metrics.csv (regime C_primary)", sealed_final="results/final_eval_sealed.csv, results/final_eval_summary.csv (regime C)"),
                recall=out_recall, recall_mean=mean, counts=counts, global_lists=top)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    if a.self_test:
        try: build(damage=True, say=say)
        except SystemExit as e: say(f"self-test: a damaged n in RCRO_LAMBD stopped the build ({e}) -> PASS"); raise SystemExit(0)
        say("self-test: FAIL (the damaged n was not caught)"); raise SystemExit(1)
    doc = build(say=say); OUT.write_text(json.dumps(doc, separators=(",", ":"))); c = doc["counts"]
    say(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size:,} bytes)")
    say(f"saved recall read for {len(doc['recall'])} domains, both models, all and unflagged; saved n equals the shown variants for every domain; recall * k is whole everywhere")
    for role in ROLES:
        say(f"{role}: {c[role]['domains']} domains, {c[role]['variants']} shown variants ({c[role]['unflagged']} unflagged); global list rows per list: {GLOBAL_ROWS}")
        for m in MODELS:
            for s in SUBSETS:
                r = doc["recall_mean"][role][m][s]; t = doc["global_lists"][role][m][s]
                say(f"  {m} {s:<9} saved mean top-10% recall {r['recall_mean']:.3f} (sd {r['recall_sd']:.3f}) over {r['domains']} domains; list rows {len(t)}, top: {t[0]['domain']} {t[0]['mutant']} predicted {t[0]['prediction']:.3f}")
    (RESULTS / "logs").mkdir(exist_ok=True); (RESULTS / "logs" / "export_ranking.txt").write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

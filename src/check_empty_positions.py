"""Day 8 (viewer clarity pass): why does a position have no shown variant? Counts only, no score and not the sealed identifier file (the guard in no_sealed.py blocks it).
What:    for every domain and every position 1..length it counts (a) the single substitutions of the assay (identifiers of single_substitutions.csv.gz, no score read), (b) the development variants (dev_splits.csv), and (c) the variants that
         appear in the already-written sealed prediction file results/sealed_predictions_m1.csv (identifiers only). A position with no development variant is classified:
           withheld   (development domains) all of its assay variants are in the sealed prediction file (so the position is not shown because it belongs to the sealed set)
           not assayed   the single-substitution table has no variant at that position
           inconsistent   anything else (reported, would need a look)
         For a development domain it also compares the number of assay variants at the withheld positions with `sealed_B` of results/sealed_per_domain.csv: the sealed B set takes whole (domain, position) groups (src/seal_heldout.py), so
         the two numbers should be equal if the empty positions are the sealed B groups.
Inputs:  data/processed/single_substitutions.csv.gz (columns DMS_filename, mutant only), data/processed/dev_splits.csv, data/processed/inventory.csv, results/sealed_predictions_m1.csv, results/sealed_per_domain.csv.
Outputs: results/empty_positions.csv (domain, position, n_assay, n_dev, n_sealed, class), results/logs/check_empty_positions.txt (the printout).
Usage:   python -I src/check_empty_positions.py"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

SHOWN = ["AMFR_HUMAN", "BBC1_YEAST", "SAV1_MOUSE"]

def main():
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s); lines.append(s)
    inv = pd.read_csv(PROCESSED / "inventory.csv"); S = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant"])
    D = pd.read_csv(PROCESSED / "dev_splits.csv", usecols=["domain", "mutant"]); P = pd.read_csv(RESULTS / "sealed_predictions_m1.csv", usecols=["domain", "mutant"]); SP = pd.read_csv(RESULTS / "sealed_per_domain.csv").set_index("domain")
    S = S.merge(inv[["DMS_filename", "domain", "seq_len"]], on="DMS_filename", validate="m:1"); S["position"] = S.mutant.str[1:-1].astype(int)
    D["position"] = D.mutant.str[1:-1].astype(int); P["position"] = P.mutant.str[1:-1].astype(int)
    assert len(S) == 65887 and len(D) + len(P) == len(S), (len(S), len(D), len(P))
    sealed_dom = set(SP.index[SP.sealed_C > 0]); rows = []
    for _, r in inv.iterrows():
        d, L = r.domain, int(r.seq_len); a = S[S.domain == d].position.value_counts(); dv = D[D.domain == d].position.value_counts(); sp = P[P.domain == d].position.value_counts()
        for pos in range(1, L + 1):
            na, nd, ns = int(a.get(pos, 0)), int(dv.get(pos, 0)), int(sp.get(pos, 0))
            if nd > 0 or (d in sealed_dom and na > 0): cl = "shown"   # a sealed domain is shown through its sealed predictions
            elif na == 0: cl = "not assayed"
            elif ns == na: cl = "withheld"
            else: cl = "inconsistent"
            rows.append(dict(domain=d, position=pos, n_assay=na, n_dev=nd, n_sealed=ns, **{"class": cl}))
    R = pd.DataFrame(rows); R.to_csv(RESULTS / "empty_positions.csv", index=False)
    say("positions with no development variant, by class (all 64 domains; 'shown' = at least one development variant)")
    say(R["class"].value_counts().to_string())
    say("\nthe three exported domains")
    for d in SHOWN:
        x = R[(R.domain == d) & (R["class"] != "shown")]
        say(f"{d}: " + ("; ".join(f"position {int(p.position)}: {p['class']} (assay variants {p.n_assay}, development {p.n_dev}, in the sealed prediction file {p.n_sealed})" for _, p in x.iterrows()) or "no empty position"))
        if d not in sealed_dom: w = x[x["class"] == "withheld"]; say(f"    assay variants at the withheld positions {int(w.n_assay.sum())} vs sealed_B of sealed_per_domain.csv {int(SP.loc[d, 'sealed_B'])} -> {'equal' if int(w.n_assay.sum()) == int(SP.loc[d, 'sealed_B']) else 'NOT equal'}")
    say("\nall development domains: empty positions and the comparison with sealed_B")
    dev = [d for d in inv.domain if d not in sealed_dom]; eq = 0; withheld_pos = 0; other = 0; detail = []
    for d in dev:
        x = R[(R.domain == d) & (R["class"] != "shown")]; w = x[x["class"] == "withheld"]; withheld_pos += len(w); other += int((x["class"] != "withheld").sum())
        ok = int(w.n_assay.sum()) == int(SP.loc[d, "sealed_B"]); eq += ok
        if not ok: detail.append(f"{d}: withheld-position variants {int(w.n_assay.sum())} vs sealed_B {int(SP.loc[d, 'sealed_B'])}")
    say(f"{len(dev)} development domains: {withheld_pos} withheld positions; {other} empty positions of another class; the withheld-position variant count equals sealed_B in {eq} of {len(dev)} domains")
    for t in detail: say("  differs: " + t)
    sd = [d for d in inv.domain if d in sealed_dom]; x = R[R.domain.isin(sd) & (R["class"] != "shown")]
    say(f"{len(sd)} sealed domains: {len(x)} positions with no variant in total; classes {x['class'].value_counts().to_dict()} (a sealed domain is shown through its sealed predictions, so only a position with no assay variant is empty)")
    (RESULTS / "logs" / "check_empty_positions.txt").write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

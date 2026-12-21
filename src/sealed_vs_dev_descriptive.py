"""Describe the sealed set against the development set: variants per domain, sequence length, Pfam and CATH label mix.

What:    descriptive only. Uses per-domain tables, never a score and never the sealed file itself:
         sealed membership comes from results/sealed_per_domain.csv (counts written by seal_heldout.py).
         No model, baseline or metric is computed on anything. Groups compared:
           sealed_C_domains  = the domains wholly sealed (no development variants)
           dev_domains       = the domains that stay in development (each also has some sealed B and A variants)
Inputs:  results/sealed_per_domain.csv, data/processed/inventory.csv (seq_len), data/processed/domain_labels.csv,
         superseded/day3_splits/domain_groups.csv (the Pfam label type per domain as the frozen rule used it; labels did not change)
Outputs: results/sealed_vs_dev_per_domain.csv, results/sealed_vs_dev_summary.csv, results/logs/sealed_vs_dev_descriptive.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/sealed_vs_dev_descriptive.py
"""
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def main():
    spd = pd.read_csv(ROOT / "results/sealed_per_domain.csv")
    inv = pd.read_csv(ROOT / "data/processed/inventory.csv")[["domain", "seq_len"]]
    lab = pd.read_csv(ROOT / "data/processed/domain_labels.csv", keep_default_na=False)
    dg = pd.read_csv(ROOT / "superseded/day3_splits/domain_groups.csv")
    # Pfam label type exactly as used by the frozen rule (clan, else family; 'clan;clan' = one domain with two clans)
    kind = {"clan": "clan", "clan;clan": "clan", "family(no clan)": "family"}
    dg["pfam_label_type"] = dg.pfam_label_type.map(kind).fillna("none")
    chk = lab.merge(dg[["domain", "pfam_label_type", "no_cath_label"]], on="domain")
    lab = lab.merge(dg[["domain", "pfam_label_type"]], on="domain")
    lab["cath_label"] = lab.cath_topology_T != ""
    assert ((~lab.cath_label) == chk.set_index("domain").loc[lab.domain, "no_cath_label"].values).all()
    lab["cath_class"] = lab.cath_class_arch.str.split(" / ").str[0].replace("", "none")
    t = spd.merge(inv, on="domain").merge(lab[["domain", "pfam_label_type", "pfam_clan", "cath_topology_T", "cath_class", "cath_label"]], on="domain")
    SS = pd.read_csv(ROOT / "results/sealed_summary.csv").set_index("regime")
    assert len(t) == 64 and t.sealed_C.sum() + t.sealed_B.sum() + t.sealed_A.sum() == int(SS.loc["total sealed", "variants"])
    t["group"] = ["sealed_C_domains" if d == 0 else "dev_domains" for d in t.dev_variants]
    assert (t.group == "sealed_C_domains").sum() == int(SS.loc["C", "domains"]) and (t.loc[t.group == "sealed_C_domains", "sealed_C"] == t.loc[t.group == "sealed_C_domains", "variants"]).all()
    t.sort_values(["group", "domain"], ascending=[False, True]).to_csv(ROOT / "results/sealed_vs_dev_per_domain.csv", index=False)

    def desc(g, name):
        r = {"group": name, "domains": len(g)}
        for col in ("variants", "seq_len"):
            q = g[col].quantile([0.25, 0.5, 0.75])
            r[f"{col}_min"], r[f"{col}_q25"], r[f"{col}_median"], r[f"{col}_q75"], r[f"{col}_max"] = g[col].min(), q[0.25], q[0.5], q[0.75], g[col].max()
            r[f"{col}_mean"] = g[col].mean()
        r["variants_total"] = int(g.variants.sum())
        for k in ("clan", "family", "none"):
            r[f"pfam_{k}"] = int((g.pfam_label_type == k).sum())
        r["cath_labelled"] = int(g.cath_label.sum()); r["cath_unlabelled"] = int((~g.cath_label).sum())
        for c in ("Mainly Alpha", "Mainly Beta", "Alpha Beta", "Few Secondary Structures", "none"):
            r[f"cath_class_{c}"] = int((g.cath_class == c).sum())
        return r
    all_g = t[t.group == "sealed_C_domains"]; dev_g = t[t.group == "dev_domains"]
    S = pd.DataFrame([desc(all_g, "sealed_C_domains (wholly sealed)"), desc(dev_g, "dev_domains"), desc(t, "all 64 domains")])
    S.to_csv(ROOT / "results/sealed_vs_dev_summary.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
    print(S.set_index("group").T.to_string())
    other = sorted(set(t.cath_class) - {"Mainly Alpha", "Mainly Beta", "Alpha Beta", "Few Secondary Structures", "none"})
    print("\nother CATH class labels (not in the table rows above):", other)
    print("\nSealed variants inside the dev domains (B + A): per-domain sealed share min / median / max =",
          f"{dev_g.sealed_share.min():.3f} / {dev_g.sealed_share.median():.3f} / {dev_g.sealed_share.max():.3f}; sealed variants {int(dev_g.sealed_B.sum() + dev_g.sealed_A.sum())}")
    print("\nSealed C domains:")
    print(all_g[["domain", "variants", "seq_len", "pfam_label_type", "pfam_clan", "cath_topology_T", "cath_class"]].to_string(index=False))


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try:
        main()
    finally:
        sys.stdout = sys.__stdout__
        (ROOT / "results/logs/sealed_vs_dev_descriptive.txt").write_text("".join(out))

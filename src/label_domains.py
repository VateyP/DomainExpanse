"""Day 3: parse cached family/fold annotation into one per-domain table (labels restricted to the construct)."""
import json, sys, pathlib
import pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import RAW, PROCESSED, MIN_OVERLAP_RESIDUES
FAM = RAW / "families"; MIN_OVERLAP = MIN_OVERLAP_RESIDUES   # residues of the hit that must lie inside the construct (value in config.py)
S = pd.read_csv(PROCESSED / "mapping_summary.csv"); M = pd.read_csv(PROCESSED / "position_maps.csv")
def load(name):
    f = FAM / name; t = f.read_text() if f.exists() else ""
    return json.loads(t) if t.strip() else None
rows = []
for r in S.itertuples():
    pdb = r.pdb.lower(); d = dict(domain=r.uniprot, pdb=r.pdb, chain=r.chain, DMS_filename=r.DMS_filename)
    t = (FAM / f"uniprot_{r.uniprot}.tsv").read_text().strip().splitlines()[1:]
    d["uniprot_acc"] = t[0].split("\t")[0] if t else None; d["n_acc_hits"] = len(t)
    # construct range in UniProt numbering from SIFTS for our chain
    sf = load(f"sifts_{pdb}.json"); lo = hi = None; d["sifts_acc_match"] = None
    if sf:
        for acc, v in sf[pdb]["UniProt"].items():
            for m in v["mappings"]:
                if acc == d["uniprot_acc"]:
                    lo = m["unp_start"] if lo is None else min(lo, m["unp_start"]); hi = m["unp_end"] if hi is None else max(hi, m["unp_end"])
        d["sifts_acc_match"] = lo is not None
    d["unp_lo"], d["unp_hi"] = lo, hi; d["pfam_scope"] = "construct (SIFTS range)"
    if lo is None: d["pfam_scope"] = "whole protein (SIFTS maps this PDB to a different accession; unverified)"
    # Pfam via InterPro, overlapping the construct
    ip = load(f"interpro_{d['uniprot_acc']}.json") if d["uniprot_acc"] else None
    allp, ovl = [], []
    for e in (ip or {}).get("results", []):
        acc, nm = e["metadata"]["accession"], e["metadata"]["name"]; allp.append(f"{acc}:{nm}")
        for p in e["proteins"]:
            for loc in p["entry_protein_locations"]:
                for fr in loc["fragments"]:
                    if (lo is None or min(hi, fr["end"]) - max(lo, fr["start"]) + 1 >= MIN_OVERLAP) and f"{acc}:{nm}" not in ovl: ovl.append(f"{acc}:{nm}")
    d["pfam_all_in_protein"] = ";".join(allp); d["pfam_in_construct"] = ";".join(ovl)
    # CATH / SCOP restricted to residues we map (author numbering, our chain)
    mine = set(M[M.DMS_filename == r.DMS_filename].pdb_resseq.dropna().astype(int))
    cath, scop = {}, {}
    cj = load(f"cath_{pdb}.json")
    if cj:
        for code, v in cj[pdb]["CATH"].items():
            n = sum(1 for m in v["mappings"] if m["chain_id"] == r.chain for x in mine if (m["start"]["author_residue_number"] <= x <= m["end"]["author_residue_number"]) or (m["start"]["author_residue_number"] > m["end"]["author_residue_number"] and (x >= m["start"]["author_residue_number"] or x <= m["end"]["author_residue_number"])))
            if n >= MIN_OVERLAP: cath[code] = (v["topology"], v["homology"], v["class"], v["architecture"], n)
    sj = load(f"scop_{pdb}.json")
    d["scop_raw_present"] = bool(sj)
    if sj:
        for sid, v in sj[pdb].get("SCOP", {}).items(): scop[sid] = v
    d["cath_codes"] = ";".join(sorted(cath)); d["cath_topology_T"] = ";".join(sorted({".".join(c.split(".")[:3]) for c in cath}))
    d["cath_topology_names"] = ";".join(sorted({v[0] for v in cath.values()})); d["cath_homology_names"] = ";".join(sorted({v[1] for v in cath.values()}))
    d["cath_class_arch"] = ";".join(sorted({f"{v[2]} / {v[3]}" for v in cath.values()}))
    d["scop_n_entries"] = len(scop)
    d["scop_fold"] = ";".join(sorted({f"{v['fold']['sunid']}:{v['fold']['description']}" for v in scop.values() if any(m["chain_id"] in (r.chain, "B" if r.uniprot == "SPA_STAAU" else r.chain) for m in v["mappings"])}))
    d["scop_sccs"] = ";".join(sorted({v["sccs"] for v in scop.values()}))
    clans = []
    for pf in [x.split(":")[0] for x in d["pfam_in_construct"].split(";") if x]:
        pj = load(f"pfam_{pf}.json"); si = (pj or {}).get("metadata", {}).get("set_info")
        clans.append(f"{si['accession']}:{si['name']}" if si else f"{pf}:(no clan)")
    d["pfam_clan"] = ";".join(sorted(set(clans)))
    rows.append(d)
T = pd.DataFrame(rows); T.to_csv(PROCESSED / "domain_labels.csv", index=False)
print("accession resolved:", int(T.uniprot_acc.notna().sum()), "of 64 | >1 accession hit:", int((T.n_acc_hits > 1).sum()), "| SIFTS accession+chain match:", int(T.sifts_acc_match.sum()), "of 64")
print("construct range in UniProt numbering found:", int(T.unp_lo.notna().sum()), "| median construct length:", float((T.unp_hi - T.unp_lo + 1).median()))
print("Pfam in construct: domains with >=1:", int((T.pfam_in_construct != "").sum()), "| without:", T[T.pfam_in_construct == ""].domain.tolist())
print("CATH in construct: domains with >=1:", int((T.cath_codes != "").sum()), "| without:", T[T.cath_codes == ""].domain.tolist())
print("SCOP: domains with an entry:", int(T.scop_raw_present.sum()), "of 64")
print(T[["domain", "pdb", "uniprot_acc", "pfam_in_construct", "cath_topology_T"]].to_string(index=False, max_colwidth=60))

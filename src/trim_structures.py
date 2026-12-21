"""Day 8 step 6: trimmed viewer copies of the 64 structure files. The originals in data/raw/structures are never written; their SHA-256 is recorded before and after.
What:    for each domain, reads data/raw/structures/<PDB>.pdb as text and writes viewer/structures/<PDB>.pdb keeping ONLY
           - the first model (everything before the first ENDMDL; a file without MODEL records is one model),
           - the exported chain (the chain of the saved position map, data/processed/mapping_summary.csv),
           - protein atoms: ATOM records, and HETATM records whose three-letter residue code Biopython's amino-acid table knows (modified residues such as MSE = selenomethionine are kept);
             water, ligands, ions, other chains, other models, ANISOU and TER records are dropped.
         Kept lines are copied unchanged; two REMARK lines are added at the top (the rule and the SHA-256 of the source file) and END at the bottom.
         The rule for 'protein atom' is the same function (is_residue) that src/export_json.py uses to look residues up.
         Then it VERIFIES, per domain, against the saved files only: (1) the original file's SHA-256 is unchanged; (2) the trimmed file has one model, one chain, only residues accepted by is_residue, and the same residues, residue names and atom counts
         as the original's first model and exported chain; (3) every position of the saved position map (data/processed/position_maps.csv: chain, PDB residue number, insertion code, amino acid) resolves to a residue of the trimmed file with the same amino acid;
         (4) the 5 A neighbour sets (src/export_json.neighbours, heavy atoms) computed on the trimmed file equal those computed on the original's chain.
Inputs:  data/raw/structures/<PDB>.pdb, data/processed/{inventory,mapping_summary,position_maps}.csv.
Outputs: viewer/structures/<PDB>.pdb (64 files), results/structure_trim.csv (one row per domain: hashes, sizes, atoms kept and dropped by reason, checks), results/logs/trim_structures.txt (the printout).
Usage:   python -I src/trim_structures.py"""
import sys, pathlib, hashlib
import pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
from Bio.Data.PDBData import protein_letters_3to1_extended as T31

VIEWER_STRUCT = ROOT / "viewer" / "structures"
RULE = "viewer copy: first model only, exported chain only, protein atoms only (ATOM, and HETATM of modified amino acids); water, ligands, other chains and other models removed"

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def trim_file(src, dst, chain):
    """write the trimmed copy of src to dst; return counts of lines kept and dropped by reason"""
    src, dst = pathlib.Path(src), pathlib.Path(dst); keep = []; c = dict(kept_atoms=0, dropped_other_models=0, dropped_other_chains=0, dropped_water_ligand=0, dropped_anisou_ter=0, n_models=0); in_first = True; seen_model = False
    for line in src.read_text().splitlines():
        rec = line[:6].strip()
        if rec == "MODEL":
            c["n_models"] += 1; seen_model = True
            if c["n_models"] > 1: in_first = False
            continue
        if rec == "ENDMDL":
            if c["n_models"] == 1: in_first = False
            continue
        if rec in ("ANISOU", "TER"):
            c["dropped_anisou_ter"] += 1; continue
        if rec not in ("ATOM", "HETATM"): continue
        if not in_first: c["dropped_other_models"] += 1; continue
        if line[21] != chain: c["dropped_other_chains"] += 1; continue
        if rec == "HETATM" and line[17:20].strip().upper() not in T31: c["dropped_water_ligand"] += 1; continue
        keep.append(line); c["kept_atoms"] += 1
    if not seen_model: c["n_models"] = 1
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(f"REMARK   0 {RULE}\nREMARK   0 source {src.name} chain {chain} sha256 {sha256_file(src)}\n" + "\n".join(keep) + "\nEND\n")
    return c

def main():
    import Bio
    from Bio.PDB import PDBParser
    import export_json as EJ                                       # is_residue and neighbours: the same functions the export uses (imported here, not at the top, so export_json can import trim_file)
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    inv = pd.read_csv(PROCESSED / "inventory.csv"); ms = pd.read_csv(PROCESSED / "mapping_summary.csv").set_index("uniprot"); pm = pd.read_csv(PROCESSED / "position_maps.csv")
    say(f"trim_structures: {len(inv)} domains; Biopython {Bio.__version__}; rule: {RULE}")
    rows = []; bad = []; parser = PDBParser(QUIET=True)
    for r in inv.itertuples():
        dom, pdb = r.domain, str(r.pdb); chain = ms.loc[dom, "chain"]; src = RAW / "structures" / f"{pdb}.pdb"; dst = VIEWER_STRUCT / f"{pdb}.pdb"
        h0 = sha256_file(src); c = trim_file(src, dst, chain); h1 = sha256_file(src)
        # (2) trimmed file against the original's first model and chain
        mo = parser.get_structure("o", str(src)); mt = parser.get_structure("t", str(dst))
        co = mo[0][chain]; ct = mt[0][chain]
        so = {(x.id, x.get_resname()): len(list(x)) for x in co if EJ.is_residue(x)}; st = {(x.id, x.get_resname()): len(list(x)) for x in ct}
        ok2 = len(mt) == 1 and [x.id for x in mt[0]] == [chain] and all(EJ.is_residue(x) for x in ct) and so == st
        # (3) the saved position map against the trimmed file
        m = pm[pm.DMS_filename == r.DMS_filename]; byid = {(x.id[1], x.id[2].strip()): x for x in ct}; res = 0; fail = 0
        for q in m.itertuples():
            if pd.isna(q.pdb_resseq): fail += 1; continue
            key = (int(q.pdb_resseq), "" if pd.isna(q.pdb_icode) else str(q.pdb_icode).strip()); x = byid.get(key)
            if x is not None and T31.get(x.get_resname().strip().upper(), "?") == q.target_aa and q.chain == chain: res += 1
            else: fail += 1
        ok3 = fail == 0 and res == len(m) == int(r.seq_len)
        # (4) neighbour sets
        ok4 = EJ.neighbours(co, None) == EJ.neighbours(ct, None)
        modk = sum(1 for x in ct if x.id[0] != " ")
        ok = (h0 == h1) and ok2 and ok3 and ok4
        if not ok: bad.append(dom)
        rows.append(dict(domain=dom, pdb=pdb, chain=chain, method=ms.loc[dom, "method"], n_models_in_source=c["n_models"], source_path=str(src.relative_to(ROOT)), source_bytes=src.stat().st_size, source_sha256=h0,
                         source_sha256_after=h1, trimmed_path=str(dst.relative_to(ROOT)), trimmed_bytes=dst.stat().st_size, trimmed_sha256=sha256_file(dst), atoms_kept=c["kept_atoms"], atoms_dropped_other_models=c["dropped_other_models"],
                         atoms_dropped_other_chains=c["dropped_other_chains"], atoms_dropped_water_ligand=c["dropped_water_ligand"], lines_dropped_anisou_ter=c["dropped_anisou_ter"], n_residues=len(ct), modified_residues_kept=modk,
                         positions=len(m), positions_resolved=res, original_unchanged=(h0 == h1), same_residues_and_atoms=ok2, map_resolves=ok3, neighbours_equal=ok4))
    R = pd.DataFrame(rows); R.to_csv(RESULTS / "structure_trim.csv", index=False)
    say(f"\noriginals (data/raw/structures): {len(R)} files, {R.source_bytes.sum():,} bytes; SHA-256 unchanged after trimming in {int(R.original_unchanged.sum())} of {len(R)}")
    say(f"trimmed copies (viewer/structures): {len(R)} files, {R.trimmed_bytes.sum():,} bytes ({R.trimmed_bytes.sum() / 1e6:.2f} MB); {R.trimmed_bytes.sum() / R.source_bytes.sum():.1%} of the originals; largest {R.loc[R.trimmed_bytes.idxmax(), 'pdb']} {R.trimmed_bytes.max():,} bytes")
    say(f"atoms kept {R.atoms_kept.sum():,}; dropped: other models {R.atoms_dropped_other_models.sum():,}, other chains {R.atoms_dropped_other_chains.sum():,}, water/ligands {R.atoms_dropped_water_ligand.sum():,}; ANISOU/TER lines {R.lines_dropped_anisou_ter.sum():,}")
    say(f"checks: same residues, residue names and atom counts as the original first model and chain: {int(R.same_residues_and_atoms.sum())} of {len(R)}; every position map row resolves to the same amino acid in the trimmed file: {int(R.map_resolves.sum())} of {len(R)} domains "
        f"({int(R.positions_resolved.sum())} of {int(R.positions.sum())} positions); 5 A neighbour sets equal: {int(R.neighbours_equal.sum())} of {len(R)}")
    for dom, why in (("RCRO_LAMBD", "insertion codes at positions 55 to 59"), ("PITX2_HUMAN", "chain P"), ("VILI_CHICK", "chain X"), ("SCIN_STAAR", "modified residues MSE at 42 and 53"), ("SPA_STAAU", "2 chains in the source file"), ("SPTN1_CHICK", "numbering jump 62 to 2")):
        x = R[R.domain == dom].iloc[0]; say(f"   {dom} ({why}): chain {x.chain}, source {x.source_bytes:,} -> trimmed {x.trimmed_bytes:,} bytes, {int(x.positions_resolved)} of {int(x.positions)} positions resolve, modified residues kept {int(x.modified_residues_kept)}, neighbours equal {x.neighbours_equal}")
    say("RESULT: " + ("ALL CHECKS PASSED" if not bad else "FAILED for " + ", ".join(bad)))
    (RESULTS / "logs" / "trim_structures.txt").write_text("\n".join(lines) + "\n")
    if bad: raise SystemExit(1)

if __name__ == "__main__":
    main()

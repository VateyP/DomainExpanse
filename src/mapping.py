"""Day 2: map ProteinGym target_seq positions to PDB residues by sequence alignment (never a constant offset)."""
import sys, warnings
import numpy as np, pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.Data.PDBData import protein_letters_3to1_extended as T31
from Bio.PDB.DSSP import residue_max_acc   # reference table only; the dssp program is not used
from Bio.Align import PairwiseAligner
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import RAW, PROCESSED
warnings.filterwarnings("ignore")
MAXACC = residue_max_acc["Sander"]

def helix_ranges(path):
    """Author-assigned helices from HELIX records: {chain: [(start,icode,end,icode)]}."""
    out = {}
    for ln in open(path):
        if ln.startswith("HELIX "):
            ch = ln[19]; out.setdefault(ch, []).append((int(ln[21:25]), ln[25].strip(), int(ln[33:37]), ln[37].strip()))
    return out

def aligner():
    a = PairwiseAligner(); a.mode = "global"
    a.match_score, a.mismatch_score = 2, -1
    a.open_gap_score, a.extend_gap_score = -3, -0.5
    a.target_end_gap_score = a.query_end_gap_score = 0   # free end gaps: chain may be longer or shorter than the domain
    return a

def chain_residues(chain):
    res = []
    for r in chain:
        if r.id[0] == " " or r.get_resname() == "MSE":
            res.append((r, T31.get(r.get_resname(), "X")))
    return res

def map_domain(row, al):
    pdb = row.pdb; path = RAW / "structures" / f"{pdb}.pdb"
    model = PDBParser(QUIET=True).get_structure(pdb, str(path))[0]      # model 1 (NMR ensembles)
    tgt = row.target_seq; best = None
    for ch in model:
        rs = chain_residues(ch)
        if len(rs) < 5: continue
        seq = "".join(a for _, a in rs); aln = al.align(tgt, seq)[0]
        ident = sum(tgt[i] == seq[j] for (a0, a1), (b0, b1) in zip(*aln.aligned) for i, j in zip(range(a0, a1), range(b0, b1)))
        if best is None or ident > best[0]: best = (ident, ch, rs, aln)
    ident, ch, rs, aln = best
    m = {}
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for i, j in zip(range(a0, a1), range(b0, b1)): m[i] = j
    # solvent accessibility on the chosen chain only (monomer burial)
    ShrakeRupley().compute(ch, level="R")
    hel = helix_ranges(path).get(ch.id, [])
    recs = []
    for i, aa in enumerate(tgt):
        if i in m:
            r, pa = rs[m[i]]; resseq, icode = r.id[1], r.id[2].strip()
            in_h = any((s, si) <= (resseq, icode) <= (e, ei) for s, si, e, ei in hel)
            rsa = r.sasa / MAXACC.get(r.get_resname(), np.nan) if r.get_resname() in MAXACC else np.nan
            recs.append(dict(target_pos=i + 1, target_aa=aa, chain=ch.id, pdb_resseq=resseq, pdb_icode=icode, pdb_aa=pa,
                             status="match" if pa == aa else "mismatch", rsa=rsa, in_helix=in_h))
        else:
            recs.append(dict(target_pos=i + 1, target_aa=aa, chain=ch.id, pdb_resseq=np.nan, pdb_icode="", pdb_aa="", status="unmapped", rsa=np.nan, in_helix=False))
    return recs, dict(chain=ch.id, n_chains=len(list(model)), n_helix_records=len(hel), n_model_res=len(rs))

if __name__ == "__main__":
    ref = pd.read_csv(RAW / "DMS_substitutions.csv"); ref = ref[ref.DMS_filename.str.contains("Tsuboyama_2023")].copy()
    ref["pdb"] = ref.DMS_id.str.split("_").str[-1]
    al = aligner(); allrecs, summ = [], []
    for r in ref.itertuples():
        recs, info = map_domain(r, al)
        df = pd.DataFrame(recs); df.insert(0, "DMS_filename", r.DMS_filename); allrecs.append(df)
        n = len(df); summ.append(dict(DMS_filename=r.DMS_filename, uniprot=r.UniProt_ID, pdb=r.pdb, seq_len=n, **info,
            n_match=(df.status == "match").sum(), n_mismatch=(df.status == "mismatch").sum(), n_unmapped=(df.status == "unmapped").sum(),
            identity_over_mapped=(df.status == "match").sum() / max(1, (df.status != "unmapped").sum()),
            helix_frac=df.in_helix.mean()))
    M = pd.concat(allrecs, ignore_index=True); S = pd.DataFrame(summ)
    M.to_csv(PROCESSED / "position_maps.csv", index=False); S.to_csv(PROCESSED / "mapping_summary.csv", index=False)
    pd.set_option("display.width", 220, "display.max_rows", 100)
    print(S.drop(columns=["DMS_filename"]).round(3).to_string())

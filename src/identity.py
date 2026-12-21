"""Day 3: pairwise global identity of the 64 domains, plus a shuffled-sequence null under the same alignment and identity definition."""
import sys, itertools, random
import numpy as np, pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import RAW, PROCESSED, RESULTS, ALIGN_MATRIX, ALIGN_GAP_OPEN, ALIGN_GAP_EXTEND, NULL_SEED, N_NULL_PER_PAIR

def make_aligner():
    a = PairwiseAligner(); a.mode = "global"
    a.substitution_matrix = substitution_matrices.load(ALIGN_MATRIX)
    a.open_gap_score, a.extend_gap_score = ALIGN_GAP_OPEN, ALIGN_GAP_EXTEND
    return a

def matches(aln, s1, s2):
    return sum(s1[i] == s2[j] for (a0, a1), (b0, b1) in zip(*aln.aligned) for i, j in zip(range(a0, a1), range(b0, b1)))

def identity(al, s1, s2):
    """(identity over shorter sequence, identity over alignment length, matches, alignment length) for the FIRST optimal alignment."""
    aln = al.align(s1, s2)[0]; m = matches(aln, s1, s2); alen = aln.shape[1]
    return m / min(len(s1), len(s2)), m / alen, m, alen

def identity_range(al, s1, s2, cap=200):
    """Min and max identity-over-shorter across up to `cap` co-optimal alignments (ties can move identity by a few residues)."""
    vals = []
    for k, aln in enumerate(al.align(s1, s2)):
        if k >= cap: break
        vals.append(matches(aln, s1, s2) / min(len(s1), len(s2)))
    return min(vals), max(vals), len(vals)

if __name__ == "__main__":
    ref = pd.read_csv(RAW / "DMS_substitutions.csv"); ref = ref[ref.DMS_filename.str.contains("Tsuboyama_2023")].reset_index(drop=True)
    names, seqs = ref.UniProt_ID.tolist(), ref.target_seq.tolist(); al = make_aligner()
    rows = []
    for (i, a), (j, b) in itertools.combinations(enumerate(seqs), 2):
        idn, ida, m, alen = identity(al, a, b); lo, hi, nopt = identity_range(al, a, b)
        rows.append(dict(i=i, j=j, a=names[i], b=names[j], len_a=len(a), len_b=len(b), matches=m, aln_len=alen, id_short=idn, id_aln=ida, id_short_min_tie=lo, id_short_max_tie=hi, n_optimal=nopt))
    P = pd.DataFrame(rows); P.to_csv(PROCESSED / "pairwise_identity.csv", index=False)
    rng = random.Random(NULL_SEED); null = []
    for r in P.itertuples():
        for _ in range(N_NULL_PER_PAIR):
            x, y = list(seqs[r.i]), list(seqs[r.j]); rng.shuffle(x); rng.shuffle(y)
            null.append(identity(al, "".join(x), "".join(y))[:2])
    N = pd.DataFrame(null, columns=["id_short", "id_aln"]); N.to_csv(RESULTS / "null_identity.csv.gz", index=False)
    print("pairs", len(P), "| null pairs", len(N), "| aligner", ALIGN_MATRIX, ALIGN_GAP_OPEN, ALIGN_GAP_EXTEND)
    q = [.5, .9, .95, .99, .999, 1.0]
    for lab, s in [("REAL id_short", P.id_short), ("NULL id_short", N.id_short), ("REAL id_aln", P.id_aln), ("NULL id_aln", N.id_aln)]:
        print(f"{lab:14s} mean {s.mean():.3f} sd {s.std():.3f} | quantiles " + " ".join(f"{int(k*1000)/10}%={s.quantile(k):.3f}" for k in q))
    print("real pairs above null max (id_short):", int((P.id_short > N.id_short.max()).sum()), "of", len(P), "| above null 99.9th pct:", int((P.id_short > N.id_short.quantile(.999)).sum()))
    for t in (0.25, 0.30, 0.40):
        print(f"threshold {t:.2f}: real pairs >= t: {int((P.id_short >= t).sum())} | null fraction >= t: {(N.id_short >= t).mean():.5f} | expected false links among 2016 pairs by chance: {(N.id_short >= t).mean()*len(P):.2f}")
    print("tie sensitivity: pairs where max-min identity across co-optimal alignments > 0.02:", int(((P.id_short_max_tie - P.id_short_min_tie) > .02).sum()), "| largest spread %.3f" % (P.id_short_max_tie - P.id_short_min_tie).max(), "| pairs with >1 optimal alignment:", int((P.n_optimal > 1).sum()))
    print("corr(id_short, id_aln) = %.3f" % P.id_short.corr(P.id_aln))

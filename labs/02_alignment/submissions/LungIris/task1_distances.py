from Bio import SeqIO
from Bio import pairwise2
from itertools import combinations

fasta_file = "data/work/LungIris/lab01/tp53_small.fa"

records = list(SeqIO.parse(fasta_file, "fasta"))

def p_distance(seq1, seq2):
    alignments = pairwise2.align.globalxx(seq1, seq2, one_alignment_only=True)
    aln1, aln2 = alignments[0].seqA, alignments[0].seqB
    differences = sum(1 for a, b in zip(aln1, aln2) if a != b)
    return differences / len(aln1)

n = len(records)
print("Distance matrix (p-distance):")
print("\t" + "\t".join([rec.id for rec in records]))
for rec1 in records:
    row = [rec1.id]
    for rec2 in records:
        if rec1.id == rec2.id:
            row.append("0.000")
        else:
            dist = p_distance(str(rec1.seq), str(rec2.seq))
            row.append(f"{dist:.3f}")
    print("\t".join(row))

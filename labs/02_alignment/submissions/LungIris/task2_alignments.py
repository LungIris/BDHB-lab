from Bio import SeqIO
from Bio import pairwise2

fasta_file = "data/work/LungIris/lab01/tp53_small.fa"
records = list(SeqIO.parse(fasta_file, "fasta"))

seq1 = str(records[0].seq)
seq2 = str(records[1].seq)
id1 = records[0].id
id2 = records[1].id

global_alignments = pairwise2.align.globalxx(seq1, seq2, one_alignment_only=True)
print(f"Global alignment between {id1} and {id2}:")
print(pairwise2.format_alignment(*global_alignments[0]))

local_alignments = pairwise2.align.localxx(seq1, seq2, one_alignment_only=True)
print(f"\nLocal alignment between {id1} and {id2}:")
print(pairwise2.format_alignment(*local_alignments[0]))

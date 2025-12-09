from Bio import SeqIO, Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import matplotlib.pyplot as plt

records = list(SeqIO.parse("sequences.fasta", "fasta"))
print(f"Loaded {len(records)} sequences:")
for rec in records:
    print(f" - {rec.id}")


msa = MultipleSeqAlignment(records)
print(f"\nCreated MultipleSeqAlignment with {msa.get_alignment_length()} columns.")

calculator = DistanceCalculator('identity')
dm = calculator.get_distance(msa)
print("\nDistance matrix:")
print(dm)

constructor = DistanceTreeConstructor()
tree = constructor.nj(dm)

outgroup_name = "Canis_lupus_COX1"
outgroup = next((rec for rec in tree.get_terminals() if rec.name == outgroup_name), None)
if outgroup:
    tree.root_with_outgroup(outgroup)
    print(f"\nTree successfully rooted with {outgroup_name}.")
else:
    print(f"\nWarning: Could not find outgroup {outgroup_name} in tree terminals.")


fig = plt.figure(figsize=(10, 6))
Phylo.draw(tree, do_show=False, branch_labels=None)
plt.title("Neighbor-Joining Tree of COX1 Sequences")
plt.savefig("tree.png", dpi=300, bbox_inches='tight')
print("Tree visualization saved as tree.png")

Phylo.write(tree, "tree.newick", "newick")
print("Tree saved as tree.newick")
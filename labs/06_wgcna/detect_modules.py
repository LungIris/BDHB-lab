import pandas as pd
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
import networkx as nx
import matplotlib.pyplot as plt

CORR_FILE = "gene_correlation_matrix.csv"
ADJ_FILE = "gene_adjacency_matrix.csv"
THRESHOLD = 0.8
MAX_MODULES = 4  

corr = pd.read_csv(CORR_FILE, index_col=0)
adjacency = pd.read_csv(ADJ_FILE, index_col=0)

dist = 1 - corr.abs()

linked = linkage(dist, method='average')
module_labels = fcluster(linked, t=MAX_MODULES, criterion='maxclust')

genes = corr.index.tolist()
modules = pd.DataFrame({"Gene": genes, "Module": module_labels})
modules.to_csv("gene_modules.csv", index=False)
print("Module assignment saved to gene_modules.csv")

G = nx.from_pandas_adjacency(adjacency)
hub_genes = []
for mod in range(1, MAX_MODULES + 1):
    mod_genes = modules[modules.Module == mod].Gene.tolist()
    subG = G.subgraph(mod_genes)
    if len(subG.nodes) == 0:
        continue
    degree_dict = dict(subG.degree())
    hub_gene = max(degree_dict, key=degree_dict.get)
    hub_genes.append((mod, hub_gene))
print("Hub genes per module:")
for mod, gene in hub_genes:
    print(f"Module {mod}: {gene}")

plt.figure(figsize=(10, 6))
dn = dendrogram(linked, labels=genes, leaf_rotation=90)
plt.title("Hierarchical Clustering Dendrogram (Modules)")
plt.ylabel("Distance")
plt.tight_layout()
plt.savefig("dendrogram_modules.png")
plt.close()
print("Dendrogram saved to dendrogram_modules.png")

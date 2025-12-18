#!/usr/bin/env python3
import pandas as pd
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt

EXPR_FILE = "tp53_expression_matrix.csv"
CORR_THRESHOLD = 0.8

df = pd.read_csv(EXPR_FILE, index_col=0)

corr = df.T.corr(method="pearson")

corr.to_csv("gene_correlation_matrix.csv")

adjacency = (corr.abs() >= CORR_THRESHOLD).astype(int)
np.fill_diagonal(adjacency.values, 0)

adjacency.to_csv("gene_adjacency_matrix.csv")

G = nx.from_pandas_adjacency(adjacency)

plt.figure(figsize=(10, 8))
pos = nx.spring_layout(G, seed=42)

nx.draw(
    G,
    pos,
    with_labels=True,
    node_size=1200,
    node_color="lightblue",
    edge_color="gray",
    font_size=9
)

plt.title("TP53 Gene Co-expression Network")
plt.tight_layout()
plt.savefig("gene_network.png")
plt.close()

print("Network constructed")
print("Files generated:")
print(" - gene_correlation_matrix.csv")
print(" - gene_adjacency_matrix.csv")
print(" - gene_network.png")

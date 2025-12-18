import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt

adjacency = pd.read_csv("gene_adjacency_matrix.csv", index_col=0)
modules = pd.read_csv("gene_modules.csv")  # columns: Gene, Module

G = nx.from_pandas_adjacency(adjacency)

module_dict = dict(zip(modules.Gene, modules.Module))
nx.set_node_attributes(G, module_dict, "module")

module_colors = {}
colors = ["red", "green", "blue", "orange", "purple", "cyan"]
for node, mod in module_dict.items():
    module_colors[node] = colors[(mod - 1) % len(colors)]

plt.figure(figsize=(12, 12))
pos = nx.spring_layout(G, seed=42)
nx.draw_networkx_nodes(G, pos, node_color=[module_colors[n] for n in G.nodes()], node_size=300)
nx.draw_networkx_edges(G, pos, alpha=0.5)
nx.draw_networkx_labels(G, pos, font_size=8)
plt.title("Gene Co-expression Network with Modules")
plt.axis("off")
plt.tight_layout()
plt.savefig("network_modules.png")
plt.close()
print("Network visualization saved to network_modules.png")

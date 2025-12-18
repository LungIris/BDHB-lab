import pandas as pd

modules = pd.read_csv("gene_modules.csv") 

tp53_module = modules.loc[modules.Gene == "TP53", "Module"].values[0]

module_genes = modules.loc[modules.Module == tp53_module, "Gene"].tolist()

print(f"TP53 is in module {tp53_module} with {len(module_genes)} genes.")
print("Genes in this module:", module_genes)

csv_path = f"module_{tp53_module}_genes.csv"
pd.DataFrame(module_genes, columns=["Gene"]).to_csv(csv_path, index=False)
print(f"Module genes saved to {csv_path}")

txt_path = f"module_{tp53_module}_genes.txt"
with open(txt_path, "w") as f:
    for gene in module_genes:
        f.write(f"{gene}\n")
print(f"Plain text gene list saved to {txt_path} (for DAVID/KEGG)")

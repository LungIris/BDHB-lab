#!/usr/bin/env python3
import numpy as np
import pandas as pd

np.random.seed(42)

genes = [
    "TP53", "MDM2", "CDKN1A", "BAX", "BBC3",
    "GADD45A", "ATM", "ATR", "CHEK1", "CHEK2",
    "BRCA1", "BRCA2", "EGFR", "MYC", "AKT1"
]

samples = [f"Sample_{i+1}" for i in range(10)]


tp53_module = ["TP53", "MDM2", "CDKN1A", "BAX", "BBC3", "GADD45A"]

data = {}

base_tp53 = np.random.normal(loc=10, scale=2, size=len(samples))

for gene in genes:
    if gene in tp53_module:
        data[gene] = base_tp53 + np.random.normal(0, 0.5, len(samples))
    else:
        data[gene] = np.random.normal(loc=8, scale=3, size=len(samples))

df = pd.DataFrame(data, index=samples).T

df = np.log2(df - df.min().min() + 1)

out_file = "tp53_expression_matrix.csv"
df.to_csv(out_file)

print(f"Expression matrix written to {out_file}")
print(df.head())

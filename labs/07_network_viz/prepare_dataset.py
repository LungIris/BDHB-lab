import pandas as pd

df = pd.read_csv("../06_wgcna/tp53_expression_matrix.csv", index_col=0)

X = df.T

# samples 1–5: normal (0), 6–10: cancer (1)
labels = [0]*5 + [1]*5
X["label"] = labels

X.to_csv("cancer_expression_ml.csv", index=True)

print("Saved dataset with shape:", X.shape)

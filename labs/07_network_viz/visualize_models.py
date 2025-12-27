import pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.svm import SVC

df = pd.read_csv("cancer_expression_ml.csv", index_col=0)

X = df.drop(columns=["label"])
y = df["label"]

scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

pca = PCA(n_components=2)
X_pca = pca.fit_transform(X_scaled)

svm = SVC(kernel="linear")
svm.fit(X_pca, y)

plt.figure()
for label in [0, 1]:
    plt.scatter(
        X_pca[y == label, 0],
        X_pca[y == label, 1],
        label=f"Class {label}"
    )

plt.xlabel("PC1")
plt.ylabel("PC2")
plt.title("PCA Projection of Gene Expression Data")
plt.legend()
plt.savefig("svm_pca_plot.png")

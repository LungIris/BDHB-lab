import pandas as pd
from sklearn.model_selection import GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

df = pd.read_csv("cancer_expression_ml.csv", index_col=0)

X = df.drop(columns=["label"])
y = df["label"]

X = X.fillna(0)

scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

param_grid = {
    "C": [0.1, 1, 10],
    "gamma": ["scale", 0.1, 1],
    "kernel": ["rbf"]
}

grid = GridSearchCV(
    SVC(),
    param_grid,
    cv=3,
    scoring="accuracy"
)

grid.fit(X_scaled, y)

print("Best parameters:", grid.best_params_)
print("Best cross-validation accuracy:", grid.best_score_)

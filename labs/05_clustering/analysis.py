import pandas as pd
import matplotlib.pyplot as plt
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster
from sklearn.feature_extraction.text import CountVectorizer

def main():
    aligned_file = "labs/05_clustering/aligned.fasta"
    try:
        alignment = AlignIO.read(aligned_file, "fasta")
    except FileNotFoundError:
        try:
            alignment = AlignIO.read("aligned.fasta", "fasta")
        except:
            print("Error: Could not find 'aligned.fasta'")
            return

    print(f"Loaded alignment with {len(alignment)} sequences.")

    print("Building Phylogenetic Tree...")
    calculator = DistanceCalculator('identity')
    dm = calculator.get_distance(alignment) 
    constructor = DistanceTreeConstructor()
    tree = constructor.nj(dm) 
    
    plt.figure(figsize=(10, 6))
    Phylo.draw(tree, do_show=False)
    plt.savefig("phylogenetic_tree.png")
    print(" Saved 'phylogenetic_tree.png'")


    names = dm.names
    matrix_list = [[dm[n1, n2] for n2 in names] for n1 in names]
    df_dist = pd.DataFrame(matrix_list, index=names, columns=names)

    print("Hierarchical Clustering")
    Z = linkage(df_dist, method='average') 
    
    plt.figure(figsize=(10, 5))
    dendrogram(Z, labels=names, leaf_rotation=90)
    plt.title("Hierarchical Clustering Dendrogram")
    plt.tight_layout()
    plt.savefig("hierarchical_dendrogram.png")
    print(" Saved 'hierarchical_dendrogram.png'")

    h_labels = fcluster(Z, t=3, criterion='maxclust')
    h_clusters = dict(zip(names, h_labels))

    print("K-Means Clustering")
   
    seqs = [str(rec.seq) for rec in alignment]
    cv = CountVectorizer(analyzer='char', ngram_range=(3, 3))
    X = cv.fit_transform(seqs).toarray()

    kmeans = KMeans(n_clusters=3, random_state=42, n_init=10)
    k_labels = kmeans.fit_predict(X)
    k_clusters = dict(zip(names, k_labels))
    
    score = silhouette_score(X, k_labels)
    print(f" -> K-Means Silhouette Score: {score:.3f}")

    print("\n" + "="*60)
    print(f"{'Species':<25} | {'Hierarchical (Dist)':<18} | {'K-Means (Seq Comp)':<18}")
    print("-" * 60)
    
    terminals = [term.name for term in tree.get_terminals()]
    for name in terminals:
        h_val = h_clusters.get(name)
        k_val = k_clusters.get(name)
        print(f"{name:<25} | {h_val:<18} | {k_val:<18}")
    print("="*60)

if __name__ == "__main__":
    main()
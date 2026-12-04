"""
Generate a simulated PC1-PC4 dataset with distinct morphological clusters.

Input : CSV with columns PC1, PC2, PC3, PC4 and Cluster (1-4), where Cluster is the
        real K-means (k = 4) label for each cell.
Output: CSV with columns PC1-PC4, Cluster (1-4) and Morphology (name).

Method: for each real cluster, take its mean and covariance in PC space, then
  1. move the cluster centre away from the overall centre (SEPARATION > 1 pushes
     clusters apart),
  2. shrink the within-cluster spread (SPREAD < 1 tightens each cluster),
  3. draw the same number of cells as the real cluster from a multivariate normal
     distribution with that centre and covariance.
Rows are shuffled at the end. The simulated cells are not measured data.

Usage: python generate_synthetic_microglia.py input.csv output.csv
Tested with Python 3.12.3, numpy 2.5.4, pandas 3.0.6.
"""
import sys
import numpy as np
import pandas as pd

SEPARATION = 1.4   # centre distance from the overall mean, relative to the real clusters
SPREAD = 0.85      # within-cluster SD relative to the real clusters
SEED = 42
NAMES = {1: "ameboid", 2: "ramified", 3: "rod-like", 4: "intermediate"}
PCS = ["PC1", "PC2", "PC3", "PC4"]

in_path = sys.argv[1] if len(sys.argv) > 1 else "pc1_4_with_kmeans_clusters.csv"
out_path = sys.argv[2] if len(sys.argv) > 2 else "synthetic_microglia_pc1_4.csv"

real = pd.read_csv(in_path)
rng = np.random.RandomState(SEED)
grand_mean = real[PCS].mean().values

pieces = []
for k in sorted(NAMES):
    cells = real.loc[real["Cluster"] == k, PCS].values
    centre = grand_mean + SEPARATION * (cells.mean(axis=0) - grand_mean)
    cov = np.cov(cells.T) * SPREAD ** 2
    sim = rng.multivariate_normal(centre, cov, size=len(cells))
    df = pd.DataFrame(sim, columns=PCS)
    df["Cluster"] = k
    df["Morphology"] = NAMES[k]
    pieces.append(df)

synthetic = pd.concat(pieces, ignore_index=True)
synthetic = synthetic.sample(frac=1, random_state=7).reset_index(drop=True)
synthetic.to_csv(out_path, index=False)
print(synthetic["Morphology"].value_counts())


# PCA Plot

# 1. Import libraries

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys

from pathlib import Path
from sklearn.decomposition import PCA


# 2. Define project and results folder

project_folder = Path(__file__).resolve().parent.parent

results_folder = project_folder / "results"
results_folder.mkdir(parents=True, exist_ok=True)


# 3. Import PCA configuration parameters

sys.path.insert(0, str(project_folder))

from configuration.PCA_config import PCAConfig

parameters = PCAConfig()


# 4. Get file path from command-line argument

if len(sys.argv) != 2:
    print("No file inputted. Enter: 'python PCA.py <TPM_file>' in command line.")
    sys.exit(1)

data_file_path = sys.argv[1]

# Check if input file exists

if not Path(data_file_path).is_file():
    print("Error: File not found:", data_file_path)
    sys.exit(1)


# 5. Read TPM data

data = pd.read_csv(data_file_path, sep="\t")

# Set gene IDs as the index

data = data.set_index("gene_id")

# Remove gene names

data = data.drop(columns=["gene_name"])

# Convert expression values to numeric

data = data.apply(pd.to_numeric, errors="coerce")

# Remove missing values

data = data.dropna()


# 6. Filter genes with low expression

filtered_data = data.loc[
    (data > parameters.min_expression).sum(axis=1)
    >= parameters.min_samples
]


# 7. Log-transform TPM values

log_expression = np.log2(filtered_data + 1)


# 8. Calculate variance for each gene

gene_variance = log_expression.var(axis=1)


# 9. Select the most variable genes

top_genes = (
    gene_variance
    .sort_values(ascending=False)
    .head(parameters.top_n_genes)
    .index
)

top_expression = log_expression.loc[top_genes]


# 10. Transpose the data for PCA

pca_input = top_expression.T


# 11. Perform PCA

pca = PCA(n_components=parameters.n_components)

pca_results = pca.fit_transform(pca_input)


# 12. Store PCA coordinates

pca_df = pd.DataFrame(
    pca_results,
    columns=["PC1", "PC2"],
    index=pca_input.index
)


# 13. Assign experimental groups

pca_df["Group"] = [
    "Il22r-/-" if sample.startswith("KO") else "Il22r+/+"
    for sample in pca_df.index
]


# 14. Calculate variance percentages

pc1_percent = pca.explained_variance_ratio_[0] * 100
pc2_percent = pca.explained_variance_ratio_[1] * 100


# 15. Create PCA plot

plt.figure(figsize=parameters.figure_size)

for group in ["Il22r+/+", "Il22r-/-"]:

    group_data = pca_df[pca_df["Group"] == group]

    plt.scatter(
        group_data["PC1"],
        group_data["PC2"],
        label=group,
        s=parameters.point_size
    )


# Label each sample

for sample in group_data.index:

    if sample.startswith("KO"):
        sample_label = sample.replace("KO", "Il22r-/-")
    else:
        sample_label = sample.replace("WT", "Il22r+/+")

    plt.annotate(
        sample_label,
        (pca_df.loc[sample, "PC1"], pca_df.loc[sample, "PC2"]),
        xytext=(5, 5),
        textcoords="offset points"
    )


# 16. Format plot

plt.xlabel(f"PC1 ({pc1_percent:.2f}% variance)")
plt.ylabel(f"PC2 ({pc2_percent:.2f}% variance)")
plt.title("PCA of granulosa-cell RNA-seq samples by Il22r+/+ and Il22r-/- genotype")
plt.legend(title="Experimental Group")
plt.grid(alpha=parameters.grid_alpha)
plt.tight_layout()


# 17. Save and display plot

plt.savefig(results_folder / "PCA_plot.png", dpi=parameters.plot_dpi)

plt.show()

print("PCA plot saved successfully!")

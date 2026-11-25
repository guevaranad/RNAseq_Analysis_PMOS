
# Heatmap of Top 50 Variable Genes
# Expression displayed using TPM values

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import sys

from pathlib import Path

# 1. Check command-line arguments
if len(sys.argv) != 2:
    print("Enter: python Heatmap.py <TPM_file>")
    sys.exit(1)

data_file_path = Path(sys.argv[1])

if not data_file_path.is_file():
    print("File not found:", data_file_path)
    sys.exit(1)

# 2. Define results folder
project_folder = Path(__file__).resolve().parent.parent
results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True)

# 3. Read TPM data
data = pd.read_csv(data_file_path, sep="\t")
data = data.set_index("gene_id")

gene_names = data["gene_name"]
data = data.drop(columns=["gene_name"])

data = data.apply(pd.to_numeric, errors="coerce")
data = data.dropna()

# 4. Filter low-expression genes
filtered_data = data.loc[(data > 1).sum(axis=1) >= 2]
gene_names = gene_names.loc[filtered_data.index]

# 5. Log-transform TPM
log_expression = np.log2(filtered_data + 1)

# 6. Select top 50 variable genes
gene_variance = log_expression.var(axis=1)
top_genes = gene_variance.sort_values(
    ascending=False
).head(50).index

top_expression = log_expression.loc[top_genes]

# 7. Calculate gene-wise Z-scores
standardized_expression = top_expression.sub(
    top_expression.mean(axis=1), axis=0
)

standardized_expression = standardized_expression.div(
    top_expression.std(axis=1).replace(0, np.nan),
    axis=0
).dropna()

# 8. Gene labels
heatmap_gene_names = gene_names.loc[
    standardized_expression.index
]

heatmap_gene_names = heatmap_gene_names.where(
    heatmap_gene_names.notna() & (heatmap_gene_names != ""),
    standardized_expression.index
)

# 9. Sample annotations
sample_groups = pd.Series(
    ["Il22r-/-" if sample.startswith("KO") else "Il22r+/+"
     for sample in standardized_expression.columns],
    index=standardized_expression.columns,
    name="Group"
)

group_colors = sample_groups.map({
    "Il22r+/+": "skyblue",
    "Il22r-/-": "salmon"
})

# Rename sample labels for display only
sample_labels = [
    sample.replace("KO", "Il22r-/-").replace("WT", "Il22r+/+")
    for sample in standardized_expression.columns
]


# 10. Create heatmap
heatmap = sns.clustermap(
    standardized_expression,
    cmap="RdBu_r",
    vmin=-2,
    vmax=2,
    center=0,
    row_cluster=True,
    col_cluster=True,
    metric="euclidean",
    method="average",
    col_colors=group_colors,
    xticklabels=sample_labels,
    yticklabels=heatmap_gene_names.tolist(),
    figsize=(10, 12),
    dendrogram_ratio=(0.18, 0.18),
    cbar_kws={
        "label": "Z-score",
        "ticks": [-2, -1, 0, 1, 2]
    }
)

heatmap.ax_heatmap.set_xlabel("RNA-seq Samples")
heatmap.ax_heatmap.set_ylabel("Genes")

heatmap.fig.suptitle(
    "Heatmap of Top 50 Variable Genes: Il22r+/+ vs. Il22r-/-",
    y=1.02
)

# 11. Save clustered gene order
# This will be used by the DEG heatmap script.

gene_order_path = results_folder / "TPM_gene_order.csv"

pd.Series(
    heatmap.data2d.index,
    name="gene_id"
).to_csv(gene_order_path, index=False)

# 12. Save heatmap
heatmap_plot_path = results_folder / "Heatmap_plot.png"

heatmap.savefig(
    heatmap_plot_path,
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("Heatmap saved:", heatmap_plot_path)
print("Gene order saved:", gene_order_path)
print("Number of genes displayed:", len(standardized_expression))

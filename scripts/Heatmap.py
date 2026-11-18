
# Import libraries
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import sys

from pathlib import Path


# 1. Check command-line arguments
if len(sys.argv) < 2:
    print("No file inputted. Enter: 'python Heatmap.py <TPM_file>' in the command line.")
    sys.exit(1)

# Get input file path
data_file_path = sys.argv[1]

# Check if input file exists
if not Path(data_file_path).is_file():
    print("File not found:", data_file_path)
    sys.exit(1)


# 2. Define results folder
project_folder = Path(__file__).resolve().parent.parent
results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True)


# 3. Read TPM data
data = pd.read_csv(data_file_path, sep="\t")

# Set gene IDs as the index
data = data.set_index("gene_id")

# Keep gene names for heatmap labels
gene_names = data["gene_name"]

# Remove gene names from expression data
data = data.drop(columns=["gene_name"])

# Convert expression values to numeric
data = data.apply(pd.to_numeric, errors="coerce")

# Remove missing values
data = data.dropna()


# 4. Filter genes with low expression
filtered_data = data.loc[(data > 1).sum(axis=1) >= 2]

# Keep gene names for filtered genes
gene_names = gene_names.loc[filtered_data.index]


# 5. Log-transform TPM values
log_expression = np.log2(filtered_data + 1)


# 6. Calculate variance for each gene
gene_variance = log_expression.var(axis=1)


# 7. Select the 50 most variable genes
top_genes = gene_variance.sort_values(ascending=False).head(50).index

top_expression = log_expression.loc[top_genes]


# 8. Standardize expression values by gene
# This makes relative expression patterns easier to compare
standardized_expression = top_expression.sub(
    top_expression.mean(axis=1), axis=0
)

standardized_expression = standardized_expression.div(
    top_expression.std(axis=1).replace(0, np.nan), axis=0
).dropna()


# 9. Add gene names to heatmap labels
heatmap_gene_names = gene_names.loc[standardized_expression.index]

# Use gene names when available; otherwise use gene IDs
heatmap_gene_names = heatmap_gene_names.where(
    heatmap_gene_names.notna() & (heatmap_gene_names != ""),
    standardized_expression.index
)


# 10. Create sample group annotations
sample_groups = pd.Series(
    ["KO" if sample.startswith("KO") else "WT"
     for sample in standardized_expression.columns],
    index=standardized_expression.columns,
    name="Group"
)

group_colors = sample_groups.map({"WT": "skyblue", "KO": "salmon"})


# 11. Create heatmap
heatmap = sns.clustermap(
    standardized_expression,
    cmap="vlag",
    row_cluster=True,
    col_cluster=True,
    col_colors=group_colors,
    xticklabels=True,
    yticklabels=heatmap_gene_names,
    figsize=(10, 12),
    center=0
)

heatmap.ax_heatmap.set_xlabel("RNA-seq Samples")
heatmap.ax_heatmap.set_ylabel("Genes")
heatmap.fig.suptitle("Heatmap of Top 50 Variable Genes", y=1.02)


# 12. Save and display heatmap
heatmap_plot_path = results_folder / "Heatmap_plot.png"

heatmap.savefig(heatmap_plot_path, dpi=300, bbox_inches="tight")

plt.show()

print("Heatmap saved successfully:", heatmap_plot_path)

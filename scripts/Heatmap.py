# Heatmap of Top 50 Variable Genes
# Expression displayed using TPM values

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import sys

from pathlib import Path


# 1. Define project folder and import configuration
project_folder = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(project_folder))

from configuration.Heatmap_config import HeatmapConfig

parameters = HeatmapConfig()


# 2. Check command-line arguments
if len(sys.argv) != 2:
    print("Enter: python Heatmap.py <TPM_file>")
    sys.exit(1)

data_file_path = Path(sys.argv[1])

if not data_file_path.is_file():
    print("File not found:", data_file_path)
    sys.exit(1)


# 3. Define results folder
results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True)

# 4. Read TPM data
data = pd.read_csv(data_file_path, sep="\t")
data = data.set_index("gene_id")

gene_names = data["gene_name"]
data = data.drop(columns=["gene_name"])

data = data.apply(pd.to_numeric, errors="coerce")
data = data.dropna()

# 5. Filter low-expression genes
filtered_data = data.loc[
    (data > parameters.min_expression).sum(axis=1)
    >= parameters.min_samples
]

gene_names = gene_names.loc[filtered_data.index]

# 6. Log-transform TPM
log_expression = np.log2(filtered_data + 1)

# 7. Select top variable genes
gene_variance = log_expression.var(axis=1)

top_genes = gene_variance.sort_values(
    ascending=parameters.ascending_variance
).head(parameters.top_n_genes).index

top_expression = log_expression.loc[top_genes]

# 8. Calculate gene-wise Z-scores
standardized_expression = top_expression.sub(
    top_expression.mean(axis=1), axis=0
)

standardized_expression = standardized_expression.div(
    top_expression.std(axis=1).replace(0, np.nan),
    axis=0
).dropna()

# 9. Gene labels
heatmap_gene_names = gene_names.loc[
    standardized_expression.index
]

heatmap_gene_names = heatmap_gene_names.where(
    heatmap_gene_names.notna() & (heatmap_gene_names != ""),
    standardized_expression.index
)

# 10. Sample annotations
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


# 11. Create heatmap
heatmap = sns.clustermap(
    standardized_expression,
    cmap=parameters.cmap,
    vmin=parameters.vmin,
    vmax=parameters.vmax,
    center=parameters.center,
    row_cluster=parameters.row_cluster,
    col_cluster=parameters.col_cluster,
    metric=parameters.metric,
    method=parameters.method,
    col_colors=group_colors,
    xticklabels=sample_labels,
    yticklabels=heatmap_gene_names.tolist(),
    figsize=parameters.figure_size,
    dendrogram_ratio=parameters.dendrogram_ratio,
    cbar_kws={
        "label": "Z-score",
        "ticks": parameters.colorbar_ticks
    }
)

heatmap.ax_heatmap.set_xlabel("RNA-seq Samples")
heatmap.ax_heatmap.set_ylabel("Genes")

heatmap.fig.suptitle(
    "Heatmap of Top 50 Variable Genes: Il22r+/+ vs. Il22r-/-",
    y=1.02
)


# 12. Save heatmap
heatmap_plot_path = results_folder / "Heatmap_plot.png"

heatmap.savefig(
    heatmap_plot_path,
    dpi=parameters.plot_dpi,
    bbox_inches="tight"
)

plt.show()

print("Heatmap saved:", heatmap_plot_path)
print("Number of genes displayed:", len(standardized_expression))
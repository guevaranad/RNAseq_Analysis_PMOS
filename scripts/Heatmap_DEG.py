# Heatmap of Top 50 Differentially Expressed Genes
# Genes selected using DESeq2 adjusted p-values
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

from configuration.Heatmap_DEG_config import HeatmapDEGConfig

parameters = HeatmapDEGConfig()


# 2. Check command-line arguments
if len(sys.argv) != 3:
    print("Enter: python Heatmap_DEG.py <TPM_file> <DESeq2_file>")
    sys.exit(1)

tpm_file_path = Path(sys.argv[1])
deseq_file_path = Path(sys.argv[2])

if not tpm_file_path.is_file():
    print("TPM file not found:", tpm_file_path)
    sys.exit(1)

if not deseq_file_path.is_file():
    print("DESeq2 file not found:", deseq_file_path)
    sys.exit(1)


# 3. Define results folder
results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True)

# 4. Read TPM and DESeq2 data
data = pd.read_csv(tpm_file_path, sep="\t")
deseq_data = pd.read_csv(deseq_file_path)

data = data.set_index("gene_id")

gene_names = data["gene_name"]
data = data.drop(columns=["gene_name"])

data = data.apply(pd.to_numeric, errors="coerce")
data = data.dropna()

# 5. Select significant DEGs
significant_genes = deseq_data[
    (deseq_data["padj"] < parameters.padj_threshold) &
    (deseq_data["padj"].notna())
].copy()

significant_genes = significant_genes.sort_values("padj")

# Check that p-values are numeric
deseq_data["padj"] = pd.to_numeric(
    deseq_data["padj"], errors="coerce"
)

# Select top significant genes
top_genes = significant_genes.head(parameters.top_n_genes)

# 6. Match DESeq2 genes with TPM genes
matching_ids = [
    gene for gene in top_genes["GENEID"]
    if gene in data.index
]

# Remove duplicate gene IDs while preserving order
matching_ids = list(dict.fromkeys(matching_ids))

selected_expression = data.loc[matching_ids]
selected_gene_names = gene_names.loc[matching_ids]

# 7. Log-transform TPM
log_expression = np.log2(selected_expression + 1)

# 8. Calculate gene-wise Z-scores
standardized_expression = log_expression.sub(
    log_expression.mean(axis=1), axis=0
)

standardized_expression = standardized_expression.div(
    log_expression.std(axis=1).replace(0, np.nan),
    axis=0
).dropna()

# 9. Gene labels
heatmap_gene_names = selected_gene_names.loc[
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
    "Il22r+/+": parameters.wt_color,
    "Il22r-/-": parameters.ko_color
})


# 11. Create heatmap

# Keep samples in the same order in both figures
sample_order = [
    s for s in parameters.sample_order
    if s in standardized_expression.columns
]

plot_data = standardized_expression.loc[:, sample_order]

# Rename sample labels for display only
sample_labels = [
    sample.replace("KO", "Il22r-/-").replace("WT", "Il22r+/+")
    for sample in plot_data.columns
]

plot_groups = sample_groups.loc[sample_order]
plot_colors = plot_groups.map({
    "Il22r+/+": parameters.wt_color,
    "Il22r-/-": parameters.ko_color
})

plot_labels = heatmap_gene_names.loc[
    plot_data.index
]

heatmap = sns.clustermap(
    plot_data,
    cmap=parameters.cmap,
    vmin=parameters.vmin,
    vmax=parameters.vmax,
    center=parameters.center,
    row_cluster=parameters.row_cluster,
    col_cluster=parameters.col_cluster,
    col_colors=plot_colors,
    xticklabels=sample_labels,
    yticklabels=plot_labels.tolist(),
    figsize=parameters.figure_size,
    dendrogram_ratio=parameters.dendrogram_ratio,
    cbar_kws={
        "label": "Z-score",
        "ticks": parameters.colorbar_ticks
    }
)

heatmap.ax_heatmap.set_xlabel("RNA-seq Samples")
heatmap.ax_heatmap.set_ylabel(
    "Significantly Differentially Expressed Genes"
)

heatmap.fig.suptitle(
    "Top 50 Differentially Expressed Genes: Il22r+/+ vs. Il22r-/- (padj < 0.05)",
    y=1.02
)


# 12. Save heatmap
heatmap_plot_path = results_folder / "Heatmap_DEG_plot.png"

heatmap.savefig(
    heatmap_plot_path,
    dpi=parameters.plot_dpi,
    bbox_inches="tight"
)

plt.show()

# 13. Print summary
print("DEG heatmap saved:", heatmap_plot_path)
print("Number of significant genes:", len(significant_genes))
print("Number of genes displayed:", len(standardized_expression))
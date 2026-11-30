# GO GSEA analysis
# Comparison of IL22R KO vs. IL22R WT
# Preranked GSEA using DESeq2 Wald statistics


# 1. Import libraries

from pathlib import Path
import sys
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import gseapy as gp


# 2. Import configuration class

project_folder = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(project_folder))

from configuration.GSEA_config import GSEAGOConfig

parameters = GSEAGOConfig()


# 3. Define input and output paths

if len(sys.argv) < 2:
    sys.exit("No file inputted. Enter: 'python GSEA.py <DESeq2_results_file>'")

input_file = Path(sys.argv[1])

results_folder = project_folder / "results" / "GSEA_GO_BP_2026_Il22r_KO_vs_WT"
results_folder.mkdir(parents=True, exist_ok=True)

gseapy_folder = results_folder / "gseapy_output"
gseapy_folder.mkdir(parents=True, exist_ok=True)


# 4. Import DESeq2 results

data = pd.read_csv(input_file)

# Check that required columns are present

required_columns = ["GENENAME", "stat"]

for column in required_columns:
    if column not in data.columns:
        sys.exit(f"Missing required column: {column}")


# 5. Prepare ranked gene list

# Keep only the gene name and Wald statistic

data = data[["GENENAME", "stat"]].copy()

# Convert Wald statistics to numeric values

data["stat"] = pd.to_numeric(data["stat"], errors="coerce")

# Remove missing gene names and statistics

data = data.dropna(subset=["GENENAME", "stat"])

# Remove empty gene names

data = data[data["GENENAME"].astype(str).str.strip() != ""]

# Calculate absolute Wald statistic

data["abs_stat"] = data["stat"].abs()

# Sort by absolute Wald statistic, largest first

data = data.sort_values("abs_stat", ascending=False)

# Remove duplicate gene symbols, keeping the largest absolute statistic

data = data.drop_duplicates(subset="GENENAME", keep="first")

# Rank genes by Wald statistic

ranking = data.set_index("GENENAME")["stat"]

ranking = ranking.sort_values(ascending=False)

# Display the first five ranked genes

print("\nTop ranked genes:")
print(ranking.head())

# Save the complete ranked gene list

ranking.to_csv(
    results_folder / "GSEA_ranked_genes.rnk",
    sep="\t",
    header=False
)

print(f"\nTotal ranked genes: {len(ranking)}")


# 6. Run preranked GSEA

print("\nRunning GO Biological Process GSEA...")

pre_res = gp.prerank(
    rnk=ranking,
    gene_sets=parameters.gene_sets,
    organism=parameters.organism,
    permutation_num=parameters.permutation_num,
    min_size=parameters.min_size,
    max_size=parameters.max_size,
    seed=parameters.seed,
    outdir=str(gseapy_folder),
    verbose=True
)

print("\nGSEA analysis complete.")


# 7. Export GSEA results

results = pre_res.res2d.copy()

results.to_csv(
    results_folder / "GSEA_GO_BP_2026_results.csv",
    index=False
)

print("\nTop 20 GSEA pathways:")
print(results.head(parameters.top_pathways_dotplot))


# 8. Prepare results for dot plot

# Select the top pathways based on FDR

dotplot_data = results.sort_values(
    "FDR q-val",
    ascending=True
).head(parameters.top_pathways_dotplot).copy()

# Calculate -log10(FDR)

dotplot_data["-log10(FDR)"] = -np.log10(
    dotplot_data["FDR q-val"].clip(
        lower=parameters.fdr_clip_lower
    )
)

# Sort pathways by NES for plotting

dotplot_data = dotplot_data.sort_values("NES")

# Create y-axis positions

y_positions = np.arange(len(dotplot_data))


# 9. Create GO GSEA dot plot

fig, ax = plt.subplots(
    figsize=parameters.dotplot_figure_size
)

scatter = ax.scatter(
    dotplot_data["NES"],
    y_positions,
    c=dotplot_data["NES"],
    cmap=parameters.dotplot_cmap,
    s=parameters.dotplot_point_size,
    edgecolors=parameters.dotplot_edge_color,
    linewidths=parameters.dotplot_line_width
)

# Add reference line at NES = 0

ax.axvline(
    x=0,
    linestyle=parameters.reference_line_style,
    color=parameters.reference_line_color,
    linewidth=parameters.reference_line_width
)

# Set pathway labels

ax.set_yticks(y_positions)
ax.set_yticklabels(
    dotplot_data["Term"],
    fontsize=parameters.y_tick_fontsize
)

# Set axis labels

ax.set_xlabel(
    "Normalized Enrichment Score (NES)",
    fontsize=parameters.x_label_fontsize
)

ax.set_ylabel(
    "GO Biological Process",
    fontsize=parameters.y_label_fontsize
)

# Set title

ax.set_title(
    "GSEA - GO Biological Process (KO vs WT)",
    fontsize=parameters.title_fontsize,
    fontweight="bold"
)

ax.tick_params(
    axis="x",
    labelsize=parameters.x_tick_fontsize
)

# Add colorbar

colorbar = plt.colorbar(scatter, ax=ax)

colorbar.set_label(
    "Normalized Enrichment Score (NES)",
    fontsize=parameters.colorbar_fontsize
)

plt.tight_layout()

# Save dot plot

plt.savefig(
    results_folder / "GSEA_GO_BP_2026_dotplot.png",
    dpi=parameters.plot_dpi
)

plt.savefig(
    results_folder / "GSEA_GO_BP_2026_dotplot.pdf",
    bbox_inches="tight"
)

plt.close()

print("\nGO GSEA dot plot saved.")


# 10. Generate individual enrichment plots for top pathways

enrichment_data = results.sort_values(
    "FDR q-val",
    ascending=True
).head(parameters.top_pathways_enrichment)

print("\nGenerating individual enrichment plots...")

for _, row in enrichment_data.iterrows():

    pathway = row["Term"]

    # Generate enrichment plot

    axes = gp.plot.gseaplot(
        rank_metric=pre_res.ranking,
        term=pathway,
        **pre_res.results[pathway]
    )

    fig = axes[0].figure

    # Set plot title

    fig.suptitle(
        pathway,
        fontsize=parameters.enrichment_title_fontsize
    )

    fig.tight_layout(
        rect=[0, 0, 1, 0.90]
    )

    # Create a safe filename

    safe_name = re.sub(
        r"[^\w.-]+",
        "_",
        pathway
    )

    # Save enrichment plot

    fig.savefig(
        results_folder / f"GSEA_Il22r_{safe_name}.png",
        dpi=parameters.plot_dpi,
        bbox_inches="tight"
    )

    plt.close(fig)

print("\nIndividual enrichment plots saved.")

print("\nGO GSEA analysis finished successfully.")
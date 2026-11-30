# GSEA using KEGG_2019_Mouse
# Comparison of JAK-STAT and TGF-beta pathways
# DESeq2 contrast: Il22r-/- vs Il22r+/+


# 1. Import libraries

from pathlib import Path
import sys
import gseapy as gp
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


# 2. Define project paths and import configuration

project_folder = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(project_folder))

from configuration.GSEA_KEGG_config import GSEA_KEGGConfig

parameters = GSEA_KEGGConfig()


# Get DESeq2 results CSV from command-line argument

if len(sys.argv) != 2:
    print("Usage: python GSEA_KEGG.py <DESeq2_results.csv>")
    sys.exit(1)

deseq_file = Path(sys.argv[1]).expanduser()

# Resolve relative paths from project folder

if not deseq_file.is_absolute():
    deseq_file = project_folder / deseq_file

# Check that input file exists

if not deseq_file.exists():
    sys.exit(f"ERROR: Input file not found: {deseq_file}")

# Define output folders

output_folder = (
    project_folder / "results" / "GSEA_KEGG_Mouse"
)

comparison_folder = (
    project_folder / "results" / "GSEA_KEGG_Mouse_Comparison"
)

output_folder.mkdir(parents=True, exist_ok=True)
comparison_folder.mkdir(parents=True, exist_ok=True)

print(f"Input file: {deseq_file}")


# 3. Prepare ranked gene list from DESeq2 results

# Read DESeq2 results CSV

deseq_data = pd.read_csv(deseq_file)

# Clean column names

deseq_data.columns = deseq_data.columns.str.strip()

# Check required columns

required_columns = ["GENENAME", "stat"]

for column in required_columns:
    if column not in deseq_data.columns:
        sys.exit(f"ERROR: Missing required column: {column}")

# Convert Wald statistic to numeric

deseq_data["stat"] = pd.to_numeric(
    deseq_data["stat"],
    errors="coerce"
)

# Remove rows with missing gene names or statistics

deseq_data = deseq_data.dropna(
    subset=["GENENAME", "stat"]
).copy()

# Clean gene symbols

deseq_data["GENENAME"] = (
    deseq_data["GENENAME"].astype(str).str.strip()
)

deseq_data = deseq_data[
    deseq_data["GENENAME"] != ""
].copy()

# Remove duplicate gene symbols
# Keep the row with the largest absolute Wald statistic

deseq_data["abs_stat"] = deseq_data["stat"].abs()

deseq_data = (
    deseq_data
    .sort_values("abs_stat", ascending=False)
    .drop_duplicates(subset="GENENAME")
)

# Create ranked gene list

ranking = deseq_data[["GENENAME", "stat"]].copy()

# Sort genes by Wald statistic, highest to lowest

ranking = ranking.sort_values(
    "stat",
    ascending=False
)

print(f"Number of ranked genes: {len(ranking)}")

# Save ranked gene list for reproducibility

ranking_file = output_folder / "GSEA_KEGG_ranked_genes.rnk"

ranking.to_csv(
    ranking_file,
    sep="\t",
    index=False,
    header=False
)

print(f"Ranked gene list saved: {ranking_file}")


# 4. Run preranked KEGG GSEA

kegg_results = gp.prerank(
    rnk=ranking,
    gene_sets=parameters.gene_sets,
    organism=parameters.organism,
    permutation_num=parameters.permutation_num,
    min_size=parameters.min_size,
    max_size=parameters.max_size,
    seed=parameters.seed,
    outdir=str(output_folder)
)

print("KEGG GSEA completed!")


# 5. Save complete GSEA results

results_df = kegg_results.res2d.copy()

results_df.to_csv(
    output_folder / "GSEA_KEGG_Mouse_results.csv",
    index=False
)

print("Complete GSEA results saved!")


# 6. Identify JAK-STAT and TGF-beta pathways

target_pathways = parameters.target_pathways

selected_pathways = []

for pathway_name, search_term in target_pathways.items():

    matching_pathway = results_df[
        results_df["Term"].str.contains(
            search_term,
            case=False,
            regex=False,
            na=False
        )
    ]

    if matching_pathway.empty:
        print(f"WARNING: {search_term} was not found.")
        continue

    pathway_result = matching_pathway.iloc[0]

    selected_pathways.append(pathway_result)

    print(f"\n{pathway_name} results:")
    print(pathway_result.to_string())


comparison_df = pd.DataFrame(selected_pathways)

comparison_df.to_csv(
    comparison_folder / "JAK_STAT_TGF_beta_results.csv",
    index=False
)

print("\nSelected pathway results saved!")


# 7. Generate individual GSEA enrichment plots

for pathway_name, search_term in target_pathways.items():

    matching_pathway = results_df[
        results_df["Term"].str.contains(
            search_term,
            case=False,
            regex=False,
            na=False
        )
    ]

    if matching_pathway.empty:
        continue

    pathway_term = matching_pathway.iloc[0]["Term"]

    # Generate enrichment plot

    gp.gseaplot(
        rank_metric=kegg_results.ranking,
        term=pathway_term,
        **kegg_results.results[pathway_term],
        ofname=str(
            comparison_folder / f"{pathway_name}_enrichment.png"
        )
    )

    print(f"Saved {pathway_name} enrichment plot!")


# 8. Prepare NES comparison plot

comparison_df["NES"] = pd.to_numeric(
    comparison_df["NES"],
    errors="coerce"
)

comparison_df["FDR q-val"] = pd.to_numeric(
    comparison_df["FDR q-val"],
    errors="coerce"
)

# Assign readable pathway names

comparison_df["Pathway"] = [
    "JAK-STAT" if "JAK-STAT" in term else "TGF-beta"
    for term in comparison_df["Term"]
]


# 9. Plot normalized enrichment scores

fig, ax = plt.subplots(figsize=parameters.nes_figure_size)

# Assign a separate vertical position to each pathway

y_positions = np.arange(len(comparison_df))

bars = ax.barh(
    y_positions,
    comparison_df["NES"],
    height=parameters.bar_height
)

# Set pathway labels

ax.set_yticks(y_positions)
ax.set_yticklabels(comparison_df["Pathway"])

# Reference line at zero

ax.axvline(
    x=0,
    linestyle=parameters.reference_line_style,
    linewidth=parameters.reference_line_width
)

ax.set_xlabel("Normalized Enrichment Score (NES)")
ax.set_ylabel("Pathway")
ax.set_title("KEGG Pathway Enrichment: Il22r-/- vs Il22r+/+")

# Add NES and FDR values to bars

for bar, nes, fdr in zip(
    bars,
    comparison_df["NES"],
    comparison_df["FDR q-val"]
):

    label_position = (
        nes + parameters.nes_label_offset
        if nes >= 0
        else nes - parameters.nes_label_offset
    )

    ax.text(
        label_position,
        bar.get_y() + bar.get_height() / 2,
        f"NES={nes:.3f} | FDR={fdr:.3f}",
        va="center",
        ha="left" if nes >= 0 else "right",
        fontsize=parameters.nes_label_fontsize
    )

plt.tight_layout()

# Save NES comparison plot

plt.savefig(
    comparison_folder / "KEGG_NES_comparison.png",
    dpi=parameters.plot_dpi,
    bbox_inches="tight"
)

plt.savefig(
    comparison_folder / "KEGG_NES_comparison.pdf",
    bbox_inches="tight"
)

plt.close()


# 10. Generate KEGG GSEA dot plot

# Convert enrichment statistics to numeric values

results_df["NES"] = pd.to_numeric(
    results_df["NES"],
    errors="coerce"
)

results_df["FDR q-val"] = pd.to_numeric(
    results_df["FDR q-val"],
    errors="coerce"
)

# Remove pathways with missing enrichment statistics

plot_results = results_df.dropna(
    subset=["NES", "FDR q-val"]
).copy()


# Select the top 20 pathways by FDR

top_pathways = (
    plot_results
    .sort_values("FDR q-val")
    .head(parameters.top_pathways_dotplot)
)


# Also include JAK-STAT and TGF-beta pathways

target_results = plot_results[
    plot_results["Term"].str.contains(
        "JAK-STAT signaling pathway|TGF-beta signaling pathway",
        case=False,
        regex=True,
        na=False
    )
]


# Combine top pathways with the two target pathways

dotplot_df = pd.concat(
    [top_pathways, target_results]
).drop_duplicates(
    subset=["Term"]
).copy()


# Calculate -log10(FDR) for dot color

dotplot_df["FDR_score"] = -np.log10(
    dotplot_df["FDR q-val"].clip(
        lower=parameters.fdr_clip_lower
    )
)


# Sort pathways by NES for easier interpretation

dotplot_df = dotplot_df.sort_values(
    "NES",
    ascending=True
)


# Create dot plot

fig, ax = plt.subplots(figsize=parameters.dotplot_figure_size)

scatter = ax.scatter(
    dotplot_df["NES"],
    dotplot_df["Term"],
    c=dotplot_df["FDR_score"],
    cmap=parameters.dotplot_cmap,
    s=parameters.dotplot_point_size,
    edgecolors=parameters.dotplot_edge_color,
    linewidths=parameters.dotplot_line_width
)


# Reference line at zero

ax.axvline(
    x=0,
    linestyle=parameters.dotplot_reference_line_style,
    color=parameters.dotplot_reference_line_color,
    linewidth=parameters.dotplot_reference_line_width
)


# Add labels and title

ax.set_xlabel(
    "Normalized Enrichment Score (NES)",
    fontsize=parameters.x_label_fontsize
)

ax.set_ylabel(
    "KEGG Pathway",
    fontsize=parameters.y_label_fontsize
)

ax.set_title(
    "KEGG GSEA Pathway Enrichment (Il22r-/- vs Il22r+/+)",
    fontsize=parameters.title_fontsize,
    fontweight="bold"
)


# Add colorbar for FDR

colorbar = plt.colorbar(
    scatter,
    ax=ax
)

colorbar.set_label(
    "-log10(FDR q-value)",
    fontsize=parameters.colorbar_fontsize
)


# Adjust plot appearance

ax.tick_params(
    axis="y",
    labelsize=parameters.y_tick_fontsize
)

ax.tick_params(
    axis="x",
    labelsize=parameters.x_tick_fontsize
)

plt.tight_layout()


# Save dot plot as PNG

plt.savefig(
    comparison_folder / "KEGG_GSEA_dotplot.png",
    dpi=parameters.plot_dpi,
    bbox_inches="tight"
)


# Save dot plot as PDF

plt.savefig(
    comparison_folder / "KEGG_GSEA_dotplot.pdf",
    bbox_inches="tight"
)

plt.close()

print("\nKEGG GSEA dot plot saved!")


# 11. Print saved results

print("\nAll KEGG GSEA analyses and plots completed!")

print(f"Results saved in: {comparison_folder}")
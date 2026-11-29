
# GSEA Analysis and Dot Plot
# Gene ranking based on DESeq2 Wald statistic
# Comparison: Il22r-/- vs. Il22r+/+

# 1. Import Python libraries
import sys
import re
import pandas as pd
import matplotlib.pyplot as plt
import gseapy as gp

from pathlib import Path


# 2. Check command-line arguments
if len(sys.argv) != 2:
    print("Enter: python GSEA.py <DE_results_file>")
    sys.exit(1)

data_file_path = Path(sys.argv[1])

# 3. Check if input file exists
if not data_file_path.is_file():
    print("File not found:", data_file_path)
    sys.exit(1)


# 4. Define project and output folders
project_folder = Path(__file__).resolve().parent.parent

results_folder = project_folder / "results"
results_folder.mkdir(parents=True, exist_ok=True)

# Dedicated folder for this GSEA analysis
gsea_folder = results_folder / "GSEA_GO_BP_2026_Il22r_KO_vs_WT"
gsea_folder.mkdir(parents=True, exist_ok=True)

# Separate folder for files generated internally by GSEApy
gseapy_output_folder = gsea_folder / "gseapy_output"
gseapy_output_folder.mkdir(parents=True, exist_ok=True)


# 5. Read DESeq2 results
data = pd.read_csv(data_file_path, sep=",")

# Clean column names
data.columns = data.columns.str.strip()


# 6. Check required columns
required_columns = ["GENENAME", "stat"]

for column in required_columns:
    if column not in data.columns:
        print("Missing required column:", column)
        sys.exit(1)


# 7. Convert Wald statistic to numeric
data["stat"] = pd.to_numeric(
    data["stat"], errors="coerce"
)


# 8. Remove missing and invalid values
data = data.dropna(subset=["GENENAME", "stat"]).copy()

# Clean gene symbols
data["GENENAME"] = data["GENENAME"].astype(str).str.strip()

# Remove empty gene symbols
data = data[data["GENENAME"] != ""].copy()


# 9. Remove duplicate gene symbols
# Keep the gene entry with the largest absolute Wald statistic

data["abs_stat"] = data["stat"].abs()

data = data.sort_values(
    "abs_stat",
    ascending=False
)

data = data.drop_duplicates(
    subset="GENENAME"
)


# 10. Create ranked gene list
# Positive Wald statistic = associated with Il22r-/-
# Negative Wald statistic = associated with Il22r+/+

ranking = data[["GENENAME", "stat"]].copy()

ranking = ranking.sort_values(
    "stat",
    ascending=False
)

if ranking.empty:
    print("Error: No valid genes available for GSEA.")
    sys.exit(1)


# 11. Save ranked gene list
ranking.to_csv(
    gsea_folder / "GSEA_ranked_genes.rnk",
    sep="\t",
    index=False,
    header=False
)

print("Number of ranked genes:", len(ranking))
print("\nTop ranked genes:")
print(ranking.head())


# 12. Run GSEA using GO Biological Process 2026

pre_res = gp.prerank(
    rnk=ranking,
    gene_sets="GO_Biological_Process_2026",
    organism="Mouse",
    permutation_num=1000,
    min_size=15,
    max_size=500,
    seed=42,
    outdir=str(gseapy_output_folder),
    verbose=True
)

print("\nGSEA analysis completed!")


# 13. Get GSEA results
results = pre_res.res2d.copy()

if results.empty:
    print("No GSEA pathways were returned.")
    sys.exit(1)

# Convert FDR values to numeric for sorting and plotting
results["FDR q-val"] = pd.to_numeric(
    results["FDR q-val"],
    errors="coerce"
)


# 14. Display the top 20 pathways
print("\nTOP 20 GSEA PATHWAYS:")

print(
    results.head(20).to_string(index=False)
)


# 15. Save GSEA results to CSV
results.to_csv(
    gsea_folder / "GSEA_GO_BP_2026_results.csv",
    index=False
)

print("\nGSEA results saved successfully!")
print("Total pathways analyzed:", len(results))



# 16. Generate GO GSEA dot plot

import numpy as np

# Convert enrichment statistics to numeric values

results["NES"] = pd.to_numeric(
    results["NES"],
    errors="coerce"
)

results["FDR q-val"] = pd.to_numeric(
    results["FDR q-val"],
    errors="coerce"
)

# Remove pathways with missing enrichment statistics

plot_results = results.dropna(
    subset=["NES", "FDR q-val"]
).copy()


# Select the top 20 pathways by FDR

dotplot_df = (
    plot_results
    .sort_values("FDR q-val")
    .head(20)
)


# Calculate -log10(FDR) for dot color

# Clip very small FDR values to avoid log10(0)

dotplot_df["FDR_score"] = -np.log10(
    dotplot_df["FDR q-val"].clip(lower=1e-300)
)


# Sort pathways by NES for easier interpretation

dotplot_df = dotplot_df.sort_values(
    "NES",
    ascending=True
)


# Create dot plot

fig, ax = plt.subplots(figsize=(11, 9))

scatter = ax.scatter(
    dotplot_df["NES"],
    dotplot_df["Term"],
    c=dotplot_df["FDR_score"],
    cmap="viridis",
    s=100,
    edgecolors="black",
    linewidths=0.4
)


# Reference line at zero

ax.axvline(
    x=0,
    linestyle="--",
    color="gray",
    linewidth=1
)


# Add labels and title

ax.set_xlabel(
    "Normalized Enrichment Score (NES)",
    fontsize=11
)

ax.set_ylabel(
    "GO Biological Process",
    fontsize=11
)

ax.set_title(
    "GO GSEA Pathway Enrichment (Il22r-/- vs Il22r+/+)",
    fontsize=14,
    fontweight="bold"
)


# Add colorbar for FDR

colorbar = plt.colorbar(
    scatter,
    ax=ax
)

colorbar.set_label(
    "-log10(FDR q-value)",
    fontsize=10
)


# Adjust plot appearance

ax.tick_params(
    axis="y",
    labelsize=9
)

ax.tick_params(
    axis="x",
    labelsize=10
)

plt.tight_layout()


# 17. Save dot plot as PNG

plot_path = (
    gsea_folder / "GSEA_GO_BP_2026_Il22r_KO_vs_WT_dotplot.png"
)

plt.savefig(
    plot_path,
    dpi=300,
    bbox_inches="tight"
)


# Save dot plot as PDF

plt.savefig(
    gsea_folder / "GSEA_GO_BP_2026_Il22r_KO_vs_WT_dotplot.pdf",
    bbox_inches="tight"
)

plt.close()

print("\nGO GSEA dot plot saved successfully!")
print("Plot location:", plot_path.resolve())


# 18. Create individual GSEA enrichment plots

# Select the top 5 pathways by FDR
top_pathways = results.sort_values("FDR q-val").head(5)

for pathway in top_pathways["Term"]:

    # Generate enrichment plot
    axes = gp.plot.gseaplot(
        rank_metric=pre_res.ranking,
        term=pathway,
        **pre_res.results[pathway]
    )

    # Get the figure associated with the GSEApy axes
    fig = axes[0].figure

    # Add overall figure title
    fig.suptitle(
        f"{pathway}\nIL22R KO vs. IL22R WT",
        fontsize=16
    )

    # Leave room for the title
    fig.tight_layout(rect=[0, 0, 1, 0.90])

    # Save each pathway plot
    safe_name = pathway.replace("/", "_").replace(" ", "_")

    fig.savefig(
        gsea_folder / f"GSEA_Il22r_{safe_name}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

print("Individual enrichment plots saved successfully!")




# GSEA Analysis and Dot Plot

# 1. Import Python libraries for running GSEA and plots
import sys
import pandas as pd
import matplotlib.pyplot as plt
import gseapy as gp

# Using Path class for organizing files better
from pathlib import Path


# 2. Check for file input and obtain file on command line
if len(sys.argv) != 2:
    print("No file inputted. Enter: 'python GSEA.py <DE_results_file>' in the command line.")
    sys.exit(1)


data_file_path = Path(sys.argv[1])

# 3. Check if file exists
if not data_file_path.is_file():
    print("File not found:", data_file_path)
    sys.exit(1)


# 4. Define results folder
project_folder = Path(__file__).resolve().parent.parent

results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True) #makes results folder if it does not exist and continues without error if it already exists


# 5. Read DESeq2 results
data = pd.read_csv(data_file_path, sep=",")

# Clean column names by removing extra spaces
data.columns = data.columns.str.strip()


# 6. Check required columns
required_columns = ["GENENAME", "stat"]

# Make error message if required columns are missing
for column in required_columns:
    if column not in data.columns:
        print("Missing required column:", column)
        sys.exit(1)


# 7. Convert Wald statistic column to numeric values instead of text.
# Any errors will 'coerce' and be replaced with NaN
data["stat"] = pd.to_numeric(data["stat"], errors="coerce")


# 8. Remove missing values(NaN) with .dropa() in the required columns
# Save each as updated 'data' variable

data = data.dropna(subset=["GENENAME", "stat"])

# Remove rows with empty gene name string or spaces
# Use .astype to turn into string and make boolean to keep if not equal an empty string
data = data[data["GENENAME"].astype(str).str.strip() != ""].copy()


# 9. Remove duplicate gene symbols
#Make a column with absolute values of each Wald statistic
data["abs_stat"] = data["stat"].abs()

# Sort rows from largest to smallest absolute Wald statistic
data = data.sort_values("abs_stat", ascending=False)

# Remove duplicates with lower absolute Wald statistic values
data = data.drop_duplicates(subset="GENENAME")


# 10. Create ranked gene list from highest to lowest Wald statistic value
# Use copy from step 8 to keep separate from newer data variables
ranking = data[["GENENAME", "stat"]].copy()
ranking = ranking.sort_values("stat", ascending=False)


# 11. Save ranked gene list for GSEA
#need to rank to track genes associated with KO vs WT expression based on the Wald statistic value
# more positive values have stronger association to KO(Il22r-/-) , more negative values have stronger association to WT(Il22r+/+)
ranking.to_csv(
    results_folder / "GSEA_ranked_genes.rnk",
    sep="\t",
    index=False,
    header=False
)

print("Number of ranked genes:", len(ranking))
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
    outdir=str(results_folder / "GSEA_GO_BP_2026"),
    verbose=True
)

print("\nGSEA analysis completed!")


# 13. Get GSEA results
results = pre_res.res2d


# 14. Display the top 20 pathways
print("\nTOP 20 GSEA PATHWAYS:")

print(results.head(20).to_string(index=False))


# 15. Save GSEA results to CSV
results.to_csv(
    results_folder / "GSEA_GO_BP_2026_results.csv",
    index=False
)

print("\nGSEA results saved successfully!")

print("Total pathways analyzed:", len(results))


# 16. Create GSEA dot plot

from gseapy import dotplot

ax = dotplot(
    results,
    column="FDR q-val",
    x="NES",
    size=6,
    top_term=20,
    title="GSEA - GO Biological Process (Il22r-/- vs. Il22r+/+)",
    figsize=(10, 8),
    cutoff=0.25
)


# 17. Save the dot plot

if ax is not None and hasattr(ax, "figure"):
    fig = ax.figure
else:
    fig = plt.gcf()

plot_path = results_folder / "GSEA_GO_BP_2026_Il22r_KO_vs_WT_dotplot.png"

fig.savefig(
    plot_path,
    dpi=300,
    bbox_inches="tight"
)

print("\nGSEA dot plot saved successfully!")
print("Plot location:", plot_path.resolve())
print("File exists:", plot_path.is_file())

plt.show()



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
        results_folder / f"GSEA_Il22r_{safe_name}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

print("Individual enrichment plots saved successfully!")

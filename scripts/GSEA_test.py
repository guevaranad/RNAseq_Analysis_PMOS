#GSEA Plot
from tokenize import PlainToken

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import gseapy as gp

from pathlib import Path
import sys

if len(sys.argv) < 2:
    print("No file inputted. Enter: 'python Volcano.py <DE_results_file>' in the command line.")
    sys.exit(1)

#1. Get the file
data_file_path = sys.argv[1]

# 2. Check if file exists
if not Path(data_file_path).is_file():
    print("File not found:", data_file_path)
    sys.exit(1)

# 3. Define results folder
project_folder = Path(__file__).resolve().parent.parent

results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True)

# 4. Read DESeq2 results
data = pd.read_csv(data_file_path, sep=",")

# Clean column names
data.columns = data.columns.str.strip()

# 5. Check required columns
required_columns = ["GENENAME", "stat"]

for column in required_columns:
    if column not in data.columns:
        print("Missing required column:", column)
        sys.exit(1)

# 6. Convert statistic to numeric
data["stat"] = pd.to_numeric(data["stat"], errors="coerce")

# 7. Remove missing values
data = data.dropna(subset=["GENENAME", "stat"])

# Remove empty gene names
data = data[data["GENENAME"].astype(str).str.strip() != ""].copy()

# 8. Remove duplicate gene symbols
# Keep the gene with the largest absolute Wald statistic
data["abs_stat"] = data["stat"].abs()

data = data.sort_values("abs_stat", ascending=False)
data = data.drop_duplicates(subset="GENENAME")

# 9. Create ranked gene list
ranking = data[["GENENAME", "stat"]].copy()

ranking = ranking.sort_values("stat", ascending=False)

# 10. Save ranked gene list
ranking.to_csv(
    results_folder / "GSEA_ranked_genes.rnk",
    sep="\t",
    index=False,
    header=False
)

print("Number of ranked genes:", len(ranking))
print(ranking.head())

# Check available mouse gene set libraries
libraries = gp.get_library_name(organism="Mouse")

print("\nAvailable GO Biological Process libraries:")

for library in libraries:
    if "GO_Biological_Process" in library:
        print(library)

print("\nAvailable Hallmark libraries:")

for library in libraries:
    if "Hallmark" in library:
        print(library)


# 11. Run GSEA using GO Biological Process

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

print("GSEA analysis completed!")

# 12. Get GSEA results
results = pre_res.res2d

# Display the top 20 pathways
print("\nTOP 20 GSEA PATHWAYS:")
print(results.head(20).to_string(index=False))

# Save results to CSV
results.to_csv(
    results_folder / "GSEA_GO_BP_2026_results.csv",
    index=False
)

print("\nGSEA results saved successfully!")
print("Total pathways analyzed:", len(results))

# 13. Create GSEA dot plot
from gseapy import dotplot

dotplot(
    results,
    column="FDR q-val",
    x="NES",
    size=6,
    top_term=20,
    title="GSEA - GO Biological Process (KO vs WT)",
    figsize=(10, 8),
    cutoff=0.25
)

plt.savefig(
    results_folder / "GSEA_GO_BP_2026_dotplot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("GSEA dot plot saved successfully!")
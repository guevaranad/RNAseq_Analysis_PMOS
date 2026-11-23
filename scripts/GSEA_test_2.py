
import pandas as pd

# Read both ranked gene files
original = pd.read_csv(
    "/Users/nadiaguevara/PycharmProjects/RNAseq_Analysis_PMOS/results/GSEA_GO_BP_2026/prerank/prerank_data.rnk",
    sep="\t",
    header=None,
    names=["Gene", "Score"]
)

gseapy = pd.read_csv(
    "/Users/nadiaguevara/PycharmProjects/RNAseq_Analysis_PMOS/results/GSEA_GO_BP_2026/prerank/GSEA_ranked_genes.rnk",
    sep="\t",
    header=None,
    names=["Gene", "Score"]
)

# Compare number of genes
print("Original genes:", len(original))
print("GSEApy genes:", len(gseapy))

# Compare gene names
print("Same genes:", set(original["Gene"]) == set(gseapy["Gene"]))

# Compare ranking statistics
merged = original.merge(
    gseapy,
    on="Gene",
    suffixes=("_original", "_gseapy"),
    how="outer",
    indicator=True
)

print("\nGene comparison:")
print(merged["_merge"].value_counts())

# Check differences in scores
matched = merged[merged["_merge"] == "both"].copy()

matched["Score_difference"] = (
    matched["Score_original"] - matched["Score_gseapy"]
)

print(
    "\nGenes with different scores:",
    (matched["Score_difference"].abs() > 1e-10).sum()
)

print(
    "Maximum score difference:",
    matched["Score_difference"].abs().max()
)

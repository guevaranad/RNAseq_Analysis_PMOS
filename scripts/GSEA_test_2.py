
import pandas as pd

results = pd.read_csv("/Users/nadiaguevara/PycharmProjects/RNAseq_Analysis_PMOS/results/GSEA_GO_BP_2026_results.csv")

# Search pathway names for relevant terms
keywords = ["jak", "stat", "tgf", "transforming growth factor", "smad"]

matches = results[
    results.astype(str)
    .apply(lambda row: row.str.contains(
        "|".join(keywords),
        case=False,
        regex=True
    ).any(), axis=1)
]

print(matches.to_string(index=False))


import gseapy as gp

libraries = gp.get_library_name(organism="Mouse")

kegg_libraries = [
    library for library in libraries
    if "KEGG" in library.upper()
]

print("Available mouse KEGG libraries:")
for library in kegg_libraries:
    print(library)

import gseapy as gp

gene_sets = gp.get_library(
    name="KEGG_2026",
    organism="Mouse"
)

print(list(gene_sets.keys())[:20])

for pathway in gene_sets:
    if "JAK-STAT" in pathway.upper() or "TGF-BETA" in pathway.upper():
        print(pathway)

import pandas as pd

ranked_genes = pd.read_csv(
    "results/GSEA_ranked_genes.rnk",
    sep="\t",
    header=None
)

print(ranked_genes.head())
print(ranked_genes.shape)
print(ranked_genes.dtypes)

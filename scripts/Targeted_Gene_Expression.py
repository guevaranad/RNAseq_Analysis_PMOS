# Targeted gene-expression analysis
# Comparison of ovulation-related genes in Il22r+/+ vs Il22r-/- granulosa cells
# DESeq2 contrast: Il22r-/- vs Il22r+/+


# 1. Import libraries

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# 2. Define project paths and import configuration

project_folder = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(project_folder))

from configuration.TG_Expression_config import TGExpressionConfig

parameters = TGExpressionConfig()


# 3. Define command-line inputs

if len(sys.argv) != 3:
    print(
        "Usage: python scripts/targeted_gene_expression.py "
        "<gene_tpm_file> <deseq_results_file>"
    )
    sys.exit(1)

gene_tpm_file = Path(sys.argv[1])
deseq_results_file = Path(sys.argv[2])

# Convert relative paths to project-folder paths
if not gene_tpm_file.is_absolute():
    gene_tpm_file = project_folder / gene_tpm_file

if not deseq_results_file.is_absolute():
    deseq_results_file = project_folder / deseq_results_file

# Check that both input files exist
for input_file in [gene_tpm_file, deseq_results_file]:
    if not input_file.exists():
        sys.exit(f"ERROR: Input file not found: {input_file}")

# Define output folder
output_folder = project_folder / "results" / parameters.output_folder
output_folder.mkdir(parents=True, exist_ok=True)

print(f"TPM input: {gene_tpm_file}")
print(f"DESeq2 input: {deseq_results_file}")


# 4. Define the seven target genes from the paper

target_genes = parameters.target_genes


# 5. Import the expression and DESeq2 results

tpm_data = pd.read_csv(
    gene_tpm_file,
    sep=None,
    engine="python"
)

deseq_results = pd.read_csv(
    deseq_results_file,
    sep=None,
    engine="python"
)

# Remove accidental spaces from column names
tpm_data.columns = tpm_data.columns.str.strip()
deseq_results.columns = deseq_results.columns.str.strip()

# Check required DESeq2 columns
required_deseq_columns = [
    "GENEID",
    "GENENAME",
    "log2FoldChange",
    "padj"
]

for column in required_deseq_columns:
    if column not in deseq_results.columns:
        sys.exit(f"ERROR: Missing DESeq2 column: {column}")

# Check required TPM columns
if "gene_id" not in tpm_data.columns:
    sys.exit("ERROR: Missing gene_id column in TPM file.")

# Define original sample columns
# Keep these names unchanged for matching the TPM data

sample_columns = parameters.sample_columns

# Check that all six sample columns are present
for sample in sample_columns:
    if sample not in tpm_data.columns:
        sys.exit(f"ERROR: Missing sample column: {sample}")


# 6. Prepare gene identifiers for matching

# Remove version numbers from Ensembl gene IDs, if present
tpm_data["gene_id_clean"] = (
    tpm_data["gene_id"].astype(str).str.split(".").str[0]
)

deseq_results["GENEID_clean"] = (
    deseq_results["GENEID"].astype(str).str.split(".").str[0]
)

# Make gene symbols consistent for matching
deseq_results["GENENAME_clean"] = (
    deseq_results["GENENAME"].astype(str).str.strip().str.lower()
)

# Convert expression and statistical columns to numeric
tpm_data[sample_columns] = tpm_data[sample_columns].apply(
    pd.to_numeric,
    errors="coerce"
)

deseq_results["log2FoldChange"] = pd.to_numeric(
    deseq_results["log2FoldChange"],
    errors="coerce"
)

deseq_results["padj"] = pd.to_numeric(
    deseq_results["padj"],
    errors="coerce"
)


# 7. Extract the seven target genes

target_gene_results = []

for gene in target_genes:

    # Find the gene in the DESeq2 results using its gene symbol
    gene_deseq = deseq_results[
        deseq_results["GENENAME_clean"] == gene.lower()
    ]

    if gene_deseq.empty:
        print(f"WARNING: {gene} was not found in DESeq2 results.")
        continue

    # Get the matching Ensembl gene ID
    gene_id = gene_deseq.iloc[0]["GENEID_clean"]

    # Find the gene in the TPM matrix
    gene_expression = tpm_data[
        tpm_data["gene_id_clean"] == gene_id
    ]

    if gene_expression.empty:
        print(f"WARNING: {gene} was not found in the TPM matrix.")
        continue

    # Get DESeq2 statistics
    log2_fold_change = gene_deseq.iloc[0]["log2FoldChange"]
    adjusted_p_value = gene_deseq.iloc[0]["padj"]

    # Extract expression values for each sample
    for sample in sample_columns:

        expression_value = gene_expression.iloc[0][sample]

        if pd.isna(expression_value):
            continue

        # Assign sample to experimental group
        if sample.startswith("WT"):
            group = parameters.wt_group
        else:
            group = parameters.ko_group

        target_gene_results.append({
            "Gene": gene,
            "Gene_ID": gene_id,
            "Sample": sample,
            "Group": group,
            "TPM": expression_value,
            "log2_TPM": np.log2(expression_value + 1),
            "log2FoldChange": log2_fold_change,
            "padj": adjusted_p_value
        })


# 8. Create the final expression dataframe

expression_results = pd.DataFrame(target_gene_results)

if expression_results.empty:
    sys.exit("ERROR: No target genes were successfully matched.")

# Save expression values and DESeq2 statistics
expression_results.to_csv(
    output_folder / parameters.results_filename,
    index=False
)

print("\nSuccessfully extracted genes:")
print(expression_results["Gene"].unique())

print("\nExpression results:")
print(expression_results)


# 9. Create expression plots

figure, axes = plt.subplots(
    nrows=parameters.nrows,
    ncols=parameters.ncols,
    figsize=parameters.figure_size
)

axes = axes.flatten()

for index, gene in enumerate(target_genes):
    axis = axes[index]
    gene_data = expression_results[
        expression_results["Gene"] == gene
    ]

    if gene_data.empty:
        axis.set_title(gene)
        axis.text(
            0.5,
            0.5,
            "Expression data unavailable",
            ha="center",
            va="center",
            transform=axis.transAxes
        )
        axis.set_xticks([])
        axis.set_yticks([])
        continue

    # Separate Il22r+/+ and Il22r-/- expression values
    wt_values = gene_data[
        gene_data["Group"] == parameters.wt_group
    ]["log2_TPM"].dropna()

    ko_values = gene_data[
        gene_data["Group"] == parameters.ko_group
    ]["log2_TPM"].dropna()

    # Plot individual biological replicates
    axis.scatter(
        np.full(len(wt_values), 1),
        wt_values,
        s=parameters.point_size,
        label=parameters.wt_group,
        zorder=3
    )

    axis.scatter(
        np.full(len(ko_values), 2),
        ko_values,
        s=parameters.point_size,
        label=parameters.ko_group,
        zorder=3
    )

    # Add horizontal lines representing group means
    for position, values in [
        (1, wt_values),
        (2, ko_values)
    ]:

        if not values.empty:
            mean_expression = values.mean()

            axis.hlines(
                mean_expression,
                position - parameters.mean_line_halfwidth,
                position + parameters.mean_line_halfwidth,
                linewidth=parameters.mean_line_width
            )

    # Retrieve DESeq2 statistics
    log2_fold_change = gene_data["log2FoldChange"].iloc[0]
    adjusted_p_value = gene_data["padj"].iloc[0]

    if pd.isna(adjusted_p_value):
        padj_label = "padj = NA"
    else:
        padj_label = f"padj = {adjusted_p_value:.3g}"

    if pd.isna(log2_fold_change):
        fold_change_label = "log2FC = NA"
    else:
        fold_change_label = f"log2FC = {log2_fold_change:.2f}"

    # Add gene name and DESeq2 statistics to plot
    axis.set_title(
        f"{gene}\n{fold_change_label}, {padj_label}"
    )

    axis.set_xticks([1, 2])
    axis.set_xticklabels([
        parameters.wt_group,
        parameters.ko_group
    ])
    axis.set_ylabel("log2(TPM + 1)")
    axis.set_xlim(*parameters.x_axis_limits)
    axis.grid(
        axis="y",
        linestyle=parameters.grid_line_style,
        alpha=parameters.grid_alpha
    )


# Remove the unused eighth subplot
figure.delaxes(axes[7])

# Add overall figure title
figure.suptitle(
    "Expression of Ovulation-Related Genes "
    "(Il22r-/- vs Il22r+/+)",
    fontsize=parameters.title_fontsize,
    fontweight="bold"
)

figure.tight_layout(rect=[0, 0, 1, 0.96])

# Save figure as PNG
figure.savefig(
    output_folder / f"{parameters.plot_filename}.png",
    dpi=parameters.plot_dpi,
    bbox_inches="tight"
)

# Save figure as PDF
figure.savefig(
    output_folder / f"{parameters.plot_filename}.pdf",
    bbox_inches="tight"
)

plt.close(figure)


# 10. Finish

print("\nTargeted gene-expression analysis completed!")
print(f"Results saved in: {output_folder}")
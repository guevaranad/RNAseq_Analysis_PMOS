#Volcano Plot:
# Import libraries
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys

from pathlib import Path


# 1. Check command-line arguments, use ! so no input other than 1 file
if len(sys.argv) != 2:
    print("No file inputted. Enter: 'python Volcano.py <DE_results_file>' in the command line.")
    sys.exit(1)

# Get input file path
data_file_path = sys.argv[1]

# Check if input file exists
if not Path(data_file_path).is_file():
    print("File not found:", data_file_path)
    sys.exit(1)


# 2. Define results folder
project_folder = Path(__file__).resolve().parent.parent

results_folder = project_folder / "results"
results_folder.mkdir(exist_ok=True)


# 3. Read differential expression results and clean columns
data = pd.read_csv(data_file_path, sep=",")
data.columns = data.columns.str.strip()

# Check column names
print("Columns found:", data.columns.tolist())

#print(data.head())
#print(data.shape)

# 4. Check required columns
required_columns = ["log2FoldChange", "padj"]

for column in required_columns:
    if column not in data.columns:
        print("Missing required column:", column)
        sys.exit(1)


# 5. Convert values to numeric
data["log2FoldChange"] = pd.to_numeric(
    data["log2FoldChange"], errors="coerce"
)

data["padj"] = pd.to_numeric(
    data["padj"], errors="coerce"
)

# Remove missing or invalid values
data = data.dropna(subset=["log2FoldChange", "padj"])

data = data[data["padj"].between(0, 1)]


# 6. Calculate negative log10 adjusted p-value
data["negative_log10_padj"] = -np.log10(
    data["padj"].clip(lower=1e-300)
)


# 7. Define significance thresholds
padj_threshold = 0.05
fold_change_threshold = 1


# 8. Categorize genes by significance
data["Significance"] = "Not significant"

data.loc[
    (data["padj"] < padj_threshold) &
    (data["log2FoldChange"] >= fold_change_threshold),
    "Significance"
] = "Upregulated"

data.loc[
    (data["padj"] < padj_threshold) &
    (data["log2FoldChange"] <= -fold_change_threshold),
    "Significance"
] = "Downregulated"


# 9. Create volcano plot
plt.figure(figsize=(9, 7))

for significance_group in [
    "Not significant",
    "Upregulated",
    "Downregulated"
]:

    group_data = data[data["Significance"] == significance_group]

    plt.scatter(
        group_data["log2FoldChange"],
        group_data["negative_log10_padj"],
        label=significance_group,
        s=20,
        alpha=0.7
    )


# 10. Add significance threshold lines
plt.axhline(
    -np.log10(padj_threshold),
    linestyle="--",
    linewidth=1
)

plt.axvline(
    fold_change_threshold,
    linestyle="--",
    linewidth=1
)

plt.axvline(
    -fold_change_threshold,
    linestyle="--",
    linewidth=1
)


# 11. Add plot labels and formatting
plt.xlabel("Log2 Fold Change (Il22r-/- vs Il22r+/+)")
plt.ylabel("-Log10 Adjusted P-value")
plt.title("Differential Gene Expression: Il22r⁻/⁻ vs. Il22r⁺/⁺")

plt.legend(title="Gene Expression")
plt.grid(alpha=0.3)
plt.tight_layout()


# 12. Save and display volcano plot
volcano_plot_path = results_folder / "Volcano_plot.png"

plt.savefig(volcano_plot_path, dpi=300)

plt.show()

print("Volcano plot saved successfully:", volcano_plot_path)

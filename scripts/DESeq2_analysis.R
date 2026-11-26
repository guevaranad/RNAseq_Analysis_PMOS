
# Differential Expression Analysis
# DESeq2: Knockout (KO) vs Wild Type (WT)


# 1. Load libraries

library(tximport)
library(DESeq2)


# 2. Define project directories

project_dir <- normalizePath(
  file.path(dirname(sys.frame(1)$ofile), ".."),
  mustWork = TRUE
)

data_dir <- file.path(project_dir, "data")
quant_dir <- file.path(data_dir, "salmon_quant")
mapping_file <- file.path(data_dir, "mapping2_sorted.txt")
results_dir <- file.path(project_dir, "results")

dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)


# 3. Identify samples automatically

sample_directories <- list.dirs(
  quant_dir,
  recursive = FALSE,
  full.names = FALSE
)

samples <- sample_directories[
  grepl("^(KO|WT)_", sample_directories)
]

samples <- sort(samples)

if (length(samples) == 0) {
  stop("No KO or WT sample folders were found.")
}

files <- file.path(quant_dir, samples, "quant.sf")
names(files) <- samples

if (!all(file.exists(files))) {
  stop("One or more Salmon quantification files are missing.")
}


# 4. Import transcript-to-gene mapping

tx2gene <- read.delim(
  mapping_file,
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
)

colnames(tx2gene) <- c("TXNAME", "GENEID", "GENENAME")

tx2gene_import <- tx2gene[, c("TXNAME", "GENEID")]


# 5. Import Salmon quantification data

txi <- tximport(
  files,
  type = "salmon",
  tx2gene = tx2gene_import,
  ignoreTxVersion = FALSE
)


# 6. Create sample metadata

condition <- ifelse(
  grepl("^KO_", samples),
  "KO",
  "WT"
)

sample_info <- data.frame(
  condition = factor(
    condition,
    levels = c("WT", "KO")
  ),
  row.names = samples
)


# 7. Create DESeq2 dataset

dds <- DESeqDataSetFromTximport(
  txi,
  colData = sample_info,
  design = ~ condition
)


# 8. Run differential expression analysis

dds <- DESeq(dds)


# 9. Extract KO vs WT results

res <- results(
  dds,
  contrast = c("condition", "KO", "WT")
)


# 10. Order results by adjusted p-value

res_ordered <- res[order(res$padj), ]


# 11. Convert results to a data frame

res_df <- as.data.frame(res)

res_df$GENEID <- rownames(res_df)


# 12. Add gene names

gene_names <- tx2gene[
  !duplicated(tx2gene$GENEID),
  c("GENEID", "GENENAME")
]

res_df$GENENAME <- gene_names$GENENAME[
  match(res_df$GENEID, gene_names$GENEID)
]


# 13. Export differential expression results

write.csv(
  res_df,
  file.path(data_dir, "DESeq2_KO_vs_WT_results.csv"),
  row.names = FALSE
)


# 14. Save DESeq2 dataset

saveRDS(
  dds,
  file.path(results_dir, "DESeq2_dataset.rds")
)


# 15. Review results

summary(res)

head(res_ordered, 10)

head(res_df)

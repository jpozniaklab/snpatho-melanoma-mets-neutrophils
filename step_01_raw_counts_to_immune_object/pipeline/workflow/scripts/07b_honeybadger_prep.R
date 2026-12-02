# Step 07b: Select top-expressed genes and compute the diploid CPM reference baseline for HoneyBADGER.
suppressPackageStartupMessages({
  library(Matrix)
  library(edgeR)
})

input_dir   <- snakemake@params[["input_dir"]]
prep_dir    <- snakemake@params[["prep_dir"]]
n_top_genes <- as.integer(snakemake@params[["n_top_genes"]])

counts <- readMM(file.path(input_dir, "counts.mtx"))
rownames(counts) <- readLines(file.path(input_dir, "genes.csv"))
colnames(counts) <- readLines(file.path(input_dir, "barcodes.csv"))
ref_bc <- readLines(file.path(input_dir, "reference_barcodes.csv"))

high_expr <- names(head(sort(Matrix::rowMeans(counts), decreasing = TRUE), n_top_genes))
ref_cpm <- cpm(as.matrix(counts[high_expr, ref_bc, drop = FALSE]), log = TRUE)
normal_ref <- rowMeans(ref_cpm)

dir.create(prep_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(counts[high_expr, , drop = FALSE], file.path(prep_dir, "counts_hvg.rds"))
saveRDS(normal_ref, file.path(prep_dir, "normal_reference.rds"))
cat(sprintf("[honeybadger_prep] %d genes, %d reference cells\n", length(high_expr), length(ref_bc)))

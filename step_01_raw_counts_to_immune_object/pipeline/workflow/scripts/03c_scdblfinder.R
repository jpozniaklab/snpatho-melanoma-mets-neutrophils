# Step 03c: Per-sample scDblFinder doublet detection from a 10x MTX triplet.
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
})

mtx_dir <- snakemake@params[["mtx_dir"]]
sample  <- snakemake@wildcards[["sample"]]
out_csv <- snakemake@output[["csv"]]

set.seed(123L)
mat <- readMM(file.path(mtx_dir, "matrix.mtx"))
rownames(mat) <- read.table(file.path(mtx_dir, "features.tsv"), stringsAsFactors = FALSE)$V1
colnames(mat) <- read.table(file.path(mtx_dir, "barcodes.tsv"), stringsAsFactors = FALSE)$V1

sce <- SingleCellExperiment(assays = list(counts = mat))
sce <- scDblFinder(sce, clusters = TRUE)

res <- data.frame(
  barcode             = colnames(sce),
  sample              = sample,
  scDblFinder_score   = sce$scDblFinder.score,
  scDblFinder_doublet = sce$scDblFinder.class == "doublet",
  stringsAsFactors    = FALSE
)
write.csv(res, out_csv, row.names = FALSE)
cat(sprintf("[scDblFinder] %s: %d/%d doublets\n", sample, sum(res$scDblFinder_doublet), nrow(res)))

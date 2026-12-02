# Step 07a: Fetch GRCh37 gene positions from Ensembl biomaRt (or copy from saved_artifacts/).
saved_dir <- snakemake@params[["saved_artifacts_dir"]]
genes_csv <- snakemake@input[["genes"]]
out_rds   <- snakemake@output[["rds"]]

if (nzchar(saved_dir)) {
  prev_genes <- file.path(saved_dir, "grch37_genes.csv")
  if (!identical(readLines(prev_genes), readLines(genes_csv))) {
    stop("Saved gene list does not match current run: ", prev_genes)
  }
  src_rds <- file.path(saved_dir, "grch37_gene_positions.rds")
  stopifnot(file.copy(src_rds, out_rds, overwrite = TRUE))
  cat(sprintf("[biomart_prefetch] reused %s\n", src_rds))
} else {
  suppressPackageStartupMessages(library(biomaRt))
  genes <- readLines(genes_csv)
  attrs <- c("hgnc_symbol", "chromosome_name", "start_position", "end_position")
  mirrors <- c("www", "useast", "asia")
  gos <- NULL
  for (attempt in seq_len(5L)) {
    mirror <- mirrors[((attempt - 1L) %% length(mirrors)) + 1L]
    gos <- tryCatch({
      mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl",
                         GRCh = as.integer(snakemake@params[["genome_build"]]), mirror = mirror)
      getBM(values = genes, attributes = attrs, filters = "hgnc_symbol", mart = mart)
    }, error = function(e) NULL)
    if (!is.null(gos) && nrow(gos) > 0L) break
    Sys.sleep(min(60L, 5L * attempt))
  }
  if (is.null(gos) || nrow(gos) == 0L) stop("biomaRt lookup failed after 5 attempts")
  gos <- gos[gos$hgnc_symbol != "" & !is.na(gos$hgnc_symbol), ]
  saveRDS(gos, out_rds)
  cat(sprintf("[biomart_prefetch] saved %d gene positions -> %s\n", nrow(gos), out_rds))
}

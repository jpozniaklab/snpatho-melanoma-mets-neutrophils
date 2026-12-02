# Step 07c: Per-patient HoneyBADGER expression-based CNV inference (offline via cached gene positions).
suppressPackageStartupMessages({
  library(HoneyBADGER)
  library(Matrix)
  library(edgeR)
  library(data.table)
})

prep_dir      <- snakemake@params[["prep_dir"]]
input_dir     <- snakemake@params[["input_dir"]]
positions_rds <- snakemake@input[["positions"]]
patient       <- snakemake@wildcards[["patient"]]
out_csv       <- snakemake@output[["csv"]]
max_cells     <- as.integer(snakemake@params[["max_cells"]])
chunk_size    <- as.integer(snakemake@params[["chunk_size"]])

# Shadow biomaRt::getBM in globalenv() so HoneyBADGER runs offline using prefetched coordinates
gos <- readRDS(positions_rds)
key_col <- if ("hgnc_symbol" %in% colnames(gos)) "hgnc_symbol" else colnames(gos)[1]
assign("getBM", function(attributes, filters, values, mart, ...) {
  sub <- gos[gos[[key_col]] %in% values, , drop = FALSE]
  sub[, intersect(attributes, colnames(sub)), drop = FALSE]
}, envir = globalenv())

counts_hvg <- readRDS(file.path(prep_dir, "counts_hvg.rds"))
normal_ref <- readRDS(file.path(prep_dir, "normal_reference.rds"))
meta <- read.csv(file.path(input_dir, "metadata.csv"), row.names = 1)

bc <- intersect(rownames(meta)[as.character(meta$patient_id) == patient], colnames(counts_hvg))
if (length(bc) == 0L) {
  write.csv(data.frame(cell_barcode = character(0), mean_cnv = numeric(0), batch = character(0)),
            out_csv, row.names = FALSE)
  quit(save = "no")
}

chunks <- if (length(bc) > max_cells) {
  n_chunks <- ceiling(length(bc) / chunk_size)
  split(bc, ceiling(seq_along(bc) / ceiling(length(bc) / n_chunks)))
} else {
  list(bc)
}

run_chunk <- function(cells, tag) {
  cpm_mat <- cpm(as.matrix(counts_hvg[, cells, drop = FALSE]), log = TRUE)
  hb <- new("HoneyBADGER", name = tag)
  hb$setGexpMats(cpm_mat, normal_ref, mart.obj = NULL,
                 filter = FALSE, scale = TRUE, verbose = FALSE, id = "hgnc_symbol")
  tmp_png <- tempfile(fileext = ".png")
  on.exit(unlink(tmp_png), add = TRUE)
  png(tmp_png, width = 1200, height = 800)
  gexp_plot <- hb$plotGexpProfile(gexp.norm.sub = hb$gexp.norm, setOrder = FALSE, returnPlot = TRUE)
  dev.off()
  m <- as.data.table(do.call(rbind, gexp_plot))
  if ("V1" %in% names(m)) m[, V1 := NULL]
  abs_cnv <- abs(as.matrix(m))
  data.frame(cell_barcode = colnames(abs_cnv), mean_cnv = colMeans(abs_cnv),
             batch = tag, stringsAsFactors = FALSE)
}

results <- lapply(seq_along(chunks), function(i) {
  tag <- if (length(chunks) > 1L) sprintf("%s_chunk%d", patient, i) else patient
  res <- run_chunk(chunks[[i]], tag)
  gc()
  res
})
out <- do.call(rbind, results)
write.csv(out, out_csv, row.names = FALSE)
cat(sprintf("[honeybadger_batch %s] wrote %d cells -> %s\n", patient, nrow(out), out_csv))

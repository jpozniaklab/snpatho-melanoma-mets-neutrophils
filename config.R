# same paths as config.py for the R script of step 6. 
# Override with the same environment variables: NEUT_DATA, NEUT_RESULTS.
DATA    <- Sys.getenv("NEUT_DATA",    file.path(ROOT, "data"))
RESULTS <- Sys.getenv("NEUT_RESULTS", file.path(ROOT, "results"))
for (d in c("tables", "figures", "objects")) dir.create(file.path(RESULTS, d), showWarnings = FALSE, recursive = TRUE)

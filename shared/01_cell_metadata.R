## shared/01_cell_metadata.R
## Cell metadata table used by Figs. 3, 5, 6 and their supplementary figures:
## one row per cell, the cell name plus every metadata column of the PPLR object
## (cell type Type.6, section TMA, Timepoint, coordinates x/y in µm, counts, ...).
## Input : the GEO object (config/paths.R)
## Output: shared/cell_meta.parquet  (330,317 cells x 40 columns, sorted by cell)
## Time  : about 1 minute

source("config/paths.R")
suppressMessages({library(Seurat); library(arrow)})

obj <- load_pplr(); tick("GEO object loaded")
meta <- data.frame(cell = colnames(obj), obj@meta.data, check.names = FALSE, row.names = NULL)
meta <- meta[order(meta$cell, method = "radix"), ]
rownames(meta) <- NULL
write_parquet(meta, file.path(SHARED, "cell_meta.parquet"))
tick(sprintf("wrote cell_meta.parquet (%d cells x %d columns)", nrow(meta), ncol(meta)))

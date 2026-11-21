## shared/03_run_nichesv2.R
## Runs NICHESv2 on the full PPLR atlas under one or all four scoring settings,
## then aggregates neighborhoods. Used by Fig. 3 (all four settings) and by
## Figs. 4-6 (raw x product).
##   raw  = Seurat "counts" layer      norm = Seurat "data" layer (LogNormalize, scale factor 10,000)
##   product / minimum = how the ligand and receptor values of an edge are combined
## Settings: spatial mode, radius 25 µm, ConnectomeDB2025 (rat), sample.col = "TMA"
##           (sections processed separately), cell.type.col = "Type.6", defaults otherwise.
## Input : the GEO object (config/paths.R)
## Output: shared/NICHESv2_PPLR_rad25_<setting>.rds  (3-9 GB each)
## Usage : Rscript shared/03_run_nichesv2.R all            (all four, one after another)
##         Rscript shared/03_run_nichesv2.R raw_product    (one setting)
## Time  : about 20 minutes per setting on 4 cores (85 min for all four on an M-series Mac),
##         peak memory about 35 GB.
## Version: written for NICHESv2 1.0.0.

source("config/paths.R")
suppressMessages({library(NICHESv2); library(Seurat)})

args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args) == 0 || args[1] == "all") SETTINGS else args
stopifnot(all(todo %in% SETTINGS))
N_CORES <- 4L
message("NICHESv2 version ", packageVersion("NICHESv2"), "; settings: ", paste(todo, collapse = ", "))

## Extract the expression inputs (480 genes, small) and free the large Seurat object
layer_of <- function(s) ifelse(grepl("^raw", s), "counts", "data")
obj <- load_pplr(); tick("GEO object loaded")
inputs_by_layer <- lapply(setNames(nm = unique(layer_of(todo))),
                          function(l) extract_NICHESInputs_Seurat(obj, assay = "Xenium", layer = l))
rm(obj); invisible(gc())
for (layer in names(inputs_by_layer)) {
  inputs <- inputs_by_layer[[layer]]
  for (s in todo[layer_of(todo) == layer]) {
    tick(sprintf("%s: scoring", s))
    niches.obj <- create_NICHESObject(
      count.mtx     = inputs$count.mtx,
      meta.data     = inputs$meta.data,
      LRM.db        = "connectomedb2025",
      species       = "rat",
      mode          = "spatial",
      sample.col    = "TMA",
      cell.type.col = "Type.6",
      rad           = 25,
      method        = sub("^(raw|norm)_", "", s),
      n.cores       = N_CORES,
      verbose       = TRUE)
    tick(sprintf("%s: aggregating neighborhoods", s))
    niches.obj <- aggregate_NICHESObject(niches.obj, cell.type.col = "Type.6", n.cores = N_CORES)
    saveRDS(niches.obj, nichesv2_rds(s))
    tick(sprintf("%s: wrote %s", s, basename(nichesv2_rds(s))))
    rm(niches.obj); invisible(gc())
  }
  inputs_by_layer[[layer]] <- NULL; rm(inputs); invisible(gc())
}

## shared/04_export_tissueplex.R
## Exports every edge of a NICHESv2 object to the edges.parquet format that
## TissuePlex reads (one row per directed edge and LRM, with cell centroids,
## score and cell types). These files are what the TissuePlex renders in
## Figs. 3A, 3C, 6C and Fig. S1A show; edges_raw_product.parquet is also read
## by Figs. 4 and 5.
## Input : shared/NICHESv2_PPLR_rad25_<setting>.rds  (from 03_run_nichesv2.R)
## Output: shared/edges_<setting>.parquet
## Usage : Rscript shared/04_export_tissueplex.R all      (or one setting name)
## Time  : about 6 minutes per setting. Each file has 168 million rows, and the export
##         needs about 50 GB of memory. Raise R's limit first, for example
##         R_MAX_VSIZE=100Gb in ~/.Renviron (it overrides a value set on the command line).

source("config/paths.R")
suppressMessages({library(NICHESv2); library(data.table); library(arrow)})

args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args) == 0 || args[1] == "all") SETTINGS else args
stopifnot(all(todo %in% SETTINGS))

## lrm_id numbers the LRMs in sorted order, and string sorting depends on the
## locale. The submitted files were sorted in en_US, which puts "Cxcl1|..." before
## "Cxcl11|..." (the C locale does the opposite). Only the numbering depends on this.
if (Sys.setlocale("LC_COLLATE", "en_US.UTF-8") == "")
  warning("en_US.UTF-8 locale not available: lrm_id numbering may differ from the submitted files")

for (s in todo) {
  niches.obj <- readRDS(nichesv2_rds(s)); tick(sprintf("%s: object loaded", s))
  ## The export reads only a few columns of three parts of the object. Dropping
  ## everything else first (in place) keeps peak memory under about 50 GB and
  ## does not change the output.
  for (part in setdiff(names(niches.obj), c("edge.list", "edge.data", "edge.meta"))) niches.obj[[part]] <- NULL
  used <- list(edge.list = "edge",
               edge.data = c("edge", "LRM", "score", "score.norm"),
               edge.meta = c("edge", "SendingCell", "ReceivingCell",
                             paste0(rep(c("Sending.", "Receiving."), each = 3), c("x", "y", "Type.6"))))
  for (part in names(used)) {
    drop <- setdiff(names(niches.obj[[part]]), used[[part]])
    if (length(drop)) niches.obj[[part]][, (drop) := NULL]
  }
  invisible(gc())
  export_to_TissuePlex(object = niches.obj, output.path = edges_parquet(s),
                       x.col = "x", y.col = "y", celltype.col = "Type.6", n.threads = 8L)
  pq <- read_parquet(edges_parquet(s), col_select = c("edge", "lrm"))
  tick(sprintf("%s: wrote %s (%s rows, %s edges, %d LRMs)", s, basename(edges_parquet(s)),
               format(nrow(pq), big.mark = ","), format(uniqueN(pq$edge), big.mark = ","), uniqueN(pq$lrm, na.rm = TRUE)))
  rm(niches.obj, pq); invisible(gc())
}

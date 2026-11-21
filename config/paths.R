## config/paths.R
## Where the pipeline finds its input and writes its outputs. Every script in
## this repository sources this file, so these are the only paths to set.
##
## Run every script from the repository root, for example:
##   Rscript shared/01_cell_metadata.R
##
## Two settings, read from environment variables if they are set:
##   NICHESV2_PAPER_GEO   the PPLR Seurat object from GEO (xenium.PPLR.20260728.Robj)
##   NICHESV2_PAPER_DATA  a folder for all outputs (about 40 GB in total)
## Otherwise, put your own paths in config/paths_local.R (not tracked by git), e.g.
##   GEO_OBJECT <- "/path/to/xenium.PPLR.20260728.Robj"
##   DATA_DIR   <- "/path/to/output/folder"

if (!file.exists("config/paths.R"))
  stop("Run scripts from the repository root (the folder that contains config/).", call. = FALSE)

GEO_OBJECT <- Sys.getenv("NICHESV2_PAPER_GEO",  unset = NA)
DATA_DIR   <- Sys.getenv("NICHESV2_PAPER_DATA", unset = NA)
if (file.exists("config/paths_local.R")) source("config/paths_local.R")
if (is.na(GEO_OBJECT) || is.na(DATA_DIR))
  stop("Set NICHESV2_PAPER_GEO and NICHESV2_PAPER_DATA, or create config/paths_local.R (see config/paths.R).",
       call. = FALSE)

## Output folder of one block (shared, fig2_efficiency, fig3_scoring, ...), created on first use.
block_dir <- function(block, ...) {
  d <- file.path(DATA_DIR, block, ...)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
SHARED <- block_dir("shared")

## The four NICHESv2 scoring settings: input layer x scoring function.
SETTINGS <- c("raw_product", "raw_minimum", "norm_product", "norm_minimum")
nichesv2_rds  <- function(setting) file.path(SHARED, sprintf("NICHESv2_PPLR_rad25_%s.rds", setting))
edges_parquet <- function(setting) file.path(SHARED, sprintf("edges_%s.parquet", setting))

## Load the GEO object and return it, whatever name it was saved under.
load_pplr <- function() {
  if (!file.exists(GEO_OBJECT)) stop("GEO object not found: ", GEO_OBJECT, call. = FALSE)
  e <- new.env()
  nm <- load(GEO_OBJECT, envir = e)
  e[[nm[1]]]
}

## Cell types left out of most summaries (expert doublet and low-count annotations).
is_excluded <- function(v) grepl("Doublet|LowCount|Low-Count|Low.Count", v)

## Print one reported value, labeled with where it appears in the manuscript.
say <- function(where, what, value) cat(sprintf("%-38s %-62s %s\n", where, what, value))

## Elapsed-time messages.
.t0 <- Sys.time()
tick <- function(msg) message(sprintf("[%5.1f min] %s", as.numeric(difftime(Sys.time(), .t0, units = "mins")), msg))

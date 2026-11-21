## shared/05_aggregation_cache.R
## Saves the neighborhood aggregation of the raw x product object as parquet
## tables, so Figs. 5 and 6 never reload the 4 GB object.
## Input : shared/NICHESv2_PPLR_rad25_raw_product.rds  (from 03_run_nichesv2.R)
## Output: shared/agg_edge.parquet         per (cell, LRM): edge counts and summed/mean
##                                         scores in the five edge categories
##         shared/nbr_composition.parquet  per cell: neighbor counts and fractions by cell type
##         shared/lrm_meta.parquet         per LRM: ligand, receptor and annotations
## Time  : about 5 minutes

source("config/paths.R")
suppressMessages({library(NICHESv2); library(data.table); library(arrow)})

obj <- readRDS(nichesv2_rds("raw_product")); tick("raw_product object loaded")
write_parquet(obj$aggregations$neighborhood.edge.agg,    file.path(SHARED, "agg_edge.parquet"))
write_parquet(obj$aggregations$neighborhood.composition, file.path(SHARED, "nbr_composition.parquet"))
write_parquet(as.data.table(obj$LRM.meta),               file.path(SHARED, "lrm_meta.parquet"))
tick("wrote agg_edge, nbr_composition and lrm_meta parquet files")

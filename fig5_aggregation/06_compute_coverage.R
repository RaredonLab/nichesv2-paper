## fig5_aggregation/06_compute_coverage.R
## Per LRM, the fraction of all 330,317 cells that get a neighborhood value from
## incoming and outgoing edges only (cov_dir, what NICHES v1 aggregated) and from the
## whole neighborhood, including edges between two neighbors (cov_full). Fig. 5C.
## Input : shared/agg_edge.parquet
## Output: fig5_aggregation/data/coverage.parquet
## Time  : about 10 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)}); setDTthreads(6)
source("fig5_aggregation/_style.R")
D <- block_dir("fig5_aggregation", "data")
NCELL <- 330317

cnt <- c("count.in","count.out","count.cross","count.self.autocrine","count.other.autocrine")
agg <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"), col_select=c("LRM",cnt)))
setnames(agg, cnt, c("n.in","n.out","n.cross","n.self","n.other"))

## (A) coverage per LRM
agg[, `:=`(dir = (n.in>0 | n.out>0), full = (n.in>0 | n.out>0 | n.cross>0))]
cov <- agg[, .(cov_dir = sum(dir)/NCELL, cov_full = sum(full)/NCELL), by=LRM]
write_parquet(cov, file.path(D,"coverage.parquet"))
cat(sprintf("coverage medians -- directional %.3f | full %.3f | fold %.1f\n",
    median(cov$cov_dir), median(cov$cov_full), median(cov$cov_full/cov$cov_dir)))

message("done")

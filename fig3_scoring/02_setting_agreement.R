## fig3_scoring/02_setting_agreement.R
## How closely do the four scoring settings agree, compared per LRM and per edge?
## Gives the agreement values in Results (Fig. 3 paragraph 3) and Methods
## (Scoring-setting comparison). Makes no plot.
##
## For each of the six pairs of settings:
##   aggregate_level        Spearman correlation of the 558 LRM totals
##   perLRM_median (q25, q75)  Spearman correlation of edge scores computed within
##                          each LRM separately, summarized over the LRMs with
##                          >= 200 sampled edges (506)
##   pooled_all, pooled_nonzero, perLRM_median_nonzero  the same with all LRMs
##                          pooled, or with edges scoring zero in either setting
##                          left out, as checks
## Uses the fixed 150,000-edge sample. Exact-duplicate rows of two Cxcl1 LRMs are
## dropped with unique() before merging (see 01_extract_scores.R).
## Input : fig3_scoring/data/score_<setting>.parquet (4), lrm_total_wide.csv
## Output: fig3_scoring/tables/concordance_edge_vs_aggregate.csv
##         fig3_scoring/tables/concordance_perLRM_edge.csv
## Time  : about 1 minute

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)})
setDTthreads(6)
data.dir  <- block_dir("fig3_scoring", "data")
inter.dir <- block_dir("fig3_scoring", "tables")
setts <- SETTINGS
lab   <- c("raw.prod", "raw.min", "norm.prod", "norm.min")

ed <- NULL
for (i in seq_along(setts)) {
  x <- unique(as.data.table(read_parquet(file.path(data.dir, paste0("score_", setts[i], ".parquet")))))
  x <- x[, c("edge", "LRM", setts[i]), with = FALSE]
  ed <- if (is.null(ed)) x else merge(ed, x, by = c("edge", "LRM"))
}

pairs <- combn(seq_along(setts), 2, simplify = FALSE)
perLRM.all <- list()
res <- rbindlist(lapply(pairs, function(p) {
  a <- setts[p[1]]; b <- setts[p[2]]
  pname <- paste(lab[p[1]], "vs", lab[p[2]])
  pooled_all <- cor(ed[[a]], ed[[b]], method = "spearman")
  nz <- ed[[a]] > 0 & ed[[b]] > 0
  pooled_nz <- cor(ed[[a]][nz], ed[[b]][nz], method = "spearman")
  per <- ed[, .(r = if (.N >= 200 && sd(get(a)) > 0 && sd(get(b)) > 0)
                       cor(get(a), get(b), method = "spearman") else NA_real_), by = LRM]
  pernz <- ed[nz, .(r = if (.N >= 200 && sd(get(a)) > 0 && sd(get(b)) > 0)
                         cor(get(a), get(b), method = "spearman") else NA_real_), by = LRM]
  perLRM.all[[pname]] <<- per[!is.na(r)][, pair := pname][]
  data.table(pair = pname,
             pooled_all = round(pooled_all, 3),
             pooled_nonzero = round(pooled_nz, 3),
             perLRM_median = round(median(per$r, na.rm = TRUE), 3),
             perLRM_q25 = round(quantile(per$r, 0.25, na.rm = TRUE), 3),
             perLRM_q75 = round(quantile(per$r, 0.75, na.rm = TRUE), 3),
             perLRM_median_nonzero = round(median(pernz$r, na.rm = TRUE), 3),
             n_lrm = sum(!is.na(per$r)))
}))
fwrite(rbindlist(perLRM.all), file.path(inter.dir, "concordance_perLRM_edge.csv"))

wide <- fread(file.path(data.dir, "lrm_total_wide.csv"))
res[, aggregate_level := sapply(pairs, function(p)
      round(cor(wide[[setts[p[1]]]], wide[[setts[p[2]]]], method = "spearman"), 3))]
fwrite(res, file.path(inter.dir, "concordance_edge_vs_aggregate.csv"))
print(res)

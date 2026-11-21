## fig5_aggregation/05_concordance_cmean.R
## The NICHESv2-vs-CellChat agreement of Fig. 5A and Fig. S4. For each LRM and cell
## type, both tools' values are summed over partner types (for NICHESv2 the mean
## edge score of each pair, so the strength does not depend on cell abundance;
## pairs with >= 10 edges and a nonzero CellChat probability). Spearman correlation
## across cell types per LRM, as sender and as receiver (LRMs with >= 5 cell types).
## Input : fig5_aggregation/data/concordance_spatial.parquet
## Output: fig5_aggregation/data/cellchat_marginals.parquet, cellchat_perLRM_rho.parquet,
##         cellchat_concordance_report.txt
## Time  : about 30 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)}); setDTthreads(6)
D <- block_dir("fig5_aggregation", "data")
MIN_EDGES <- 10L

m <- as.data.table(read_parquet(file.path(D,"concordance_spatial.parquet")))
m <- m[!is.na(cc_prob) & cc_prob>0 & !is.na(n2_score) & n_edges>=MIN_EDGES]

## marginalise: per-pair intensity summed over partner types (both tools)
build_marg <- function(val, role) {
  key <- if (role=="sender") "sending_type" else "receiving_type"
  n2 <- m[, .(n2=sum(get(val))), by=c("lrm", key)]
  cc <- m[, .(cc=sum(cc_prob )), by=c("lrm", key)]
  x  <- merge(n2, cc, by=c("lrm", key)); setnames(x, key, "type")
  x[, role := role][]
}
per_rho <- function(x, basis) x[, .(rho=if(.N>=5) suppressWarnings(as.numeric(cor(n2,cc,method="spearman"))) else NA_real_),
                                by=.(lrm, role)][is.finite(rho)][, basis:=basis][]
top_match <- function(x) {
  t <- merge(x[order(-n2),.SD[1],by=.(lrm,role)][,.(lrm,role,a=type)],
             x[order(-cc),.SD[1],by=.(lrm,role)][,.(lrm,role,b=type)], by=c("lrm","role"))
  t[, .(topmatch=mean(a==b), n=.N), by=role]
}

## PRIMARY: raw intensity
prim <- rbind(build_marg("n2_score","sender"), build_marg("n2_score","receiver"))
rho.prim <- per_rho(prim, "cmean_raw")
write_parquet(prim,      file.path(D,"cellchat_marginals.parquet"))
write_parquet(rho.prim,  file.path(D,"cellchat_perLRM_rho.parquet"))
tm.prim <- top_match(prim)

## ROBUSTNESS: normalised intensity
norm <- rbind(build_marg("n2_norm","sender"), build_marg("n2_norm","receiver"))
rho.norm <- per_rho(norm, "cmean_norm"); tm.norm <- top_match(norm)

sink(file.path(D,"cellchat_concordance_report.txt"), split=TRUE)
cat("== 05 Fig. 5A concordance ==\n", format(Sys.time()), sprintf("| MIN_EDGES=%d\n", MIN_EDGES))
cat("\n### PRIMARY: cmean-per-pair (raw) intensity, marginalised over partners ###\n")
for (rl in c("sender","receiver")) {
  s <- rho.prim[role==rl]; tm <- tm.prim[role==rl]
  cat(sprintf("  %-8s : per-pathway median Spearman rho = %.3f (n=%d pathways) | top-type match = %.2f\n",
      rl, median(s$rho), nrow(s), tm$topmatch))
}
cat("\n### ROBUSTNESS (methods/supplement) ###\n")
for (rl in c("sender","receiver")) {
  s <- rho.norm[role==rl]; tm <- tm.norm[role==rl]
  cat(sprintf("  normalised-intensity %-8s: median rho = %.3f | top-match = %.2f\n", rl, median(s$rho), tm$topmatch))
}
cat("  sum-based check: see concordance_spatial_report.txt (04)\n")
cat("  NOTE: raw > normalised agreement -> part of the concordance is carried by\n",
    "        shared expression magnitude (both tools reflect expression level).\n")
cat("\ndone\n"); sink()

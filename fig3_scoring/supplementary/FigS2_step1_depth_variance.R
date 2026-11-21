## fig3_scoring/supplementary/FigS2_step1_depth_variance.R
## Additional file 1: Fig. S2, step 1 of 3 (tables only; panels in step 3).
## How much of the variance in each setting's scores goes with the transcript
## count (nCount) and the number of detected genes (nFeature) of an edge's two
## cells?
##   response  : each edge's score percentile within its LRM, per setting
##   predictors: geometric mean nCount and geometric mean nFeature of the two
##               cells, log10, each as a natural spline (4 df)
##   fits      : count only, feature only, both; R^2 split into unique count,
##               unique feature and shared parts. Fitted within each LRM
##               (the values reported, Fig. S2B) and pooled over LRMs.
## Fixed 150,000-edge sample; 506 LRMs with >= 200 distinct sampled edges; edges
## with a zero-count cell dropped. Only nonzero scores are stored, so this
## describes how the settings differ on detected interactions.
## Input : fig3_scoring/data/score_<setting>.parquet (4), edge_list.parquet;
##         shared/cell_meta.parquet
## Output: fig3_scoring/tables/s10_depth_variance_partition.csv  (pooled)
##         fig3_scoring/tables/s10_depth_variance_by_lrm.csv     (per LRM)
## Time  : about 2 minutes

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2)
                  library(patchwork); library(splines)})
setDTthreads(8)

data.dir  <- block_dir("fig3_scoring", "data")
inter.dir <- block_dir("fig3_scoring", "tables")

MIN_LRM_EDGES <- 200L
SPLINE_DF     <- 4L
## Plain "x", as in the Figure 3 legends: this R's png device cannot draw the
## Unicode multiplication sign (or a Unicode rho) and prints ".." instead.
## rho is drawn with plotmath, as in s07.
SETTINGS <- c(raw_product = "raw x product", raw_minimum = "raw x minimum",
              norm_product = "norm x product", norm_minimum = "norm x minimum")
OI <- c(count = "#E69F00", shared = "#56B4E9", feature = "#CC79A7", other = "#BBBBBB")

project_theme <- theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(panel.grid       = element_blank(),
        panel.border     = element_blank(),
        axis.line        = element_line(colour = "black", linewidth = 0.4),
        axis.ticks       = element_line(colour = "black", linewidth = 0.4),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        strip.background = element_blank())

## ---- scores: four settings, same edges --------------------------------------
lrm.keep <- NULL
ed <- NULL
## (edge, LRM) is not unique for two Cxcl1 interactions (CLAUDE.md gotcha):
## the duplicates are exact copies, so drop them BEFORE counting. Counting
## rows instead lets both through the 200-edge bar -- Cxcl1|Cxcr1 has 60
## distinct sampled edges and Cxcl1|Cxcr2 109, but a merge of two files turns
## each duplicate into 4 rows (240 and 436). That is how the earlier
## per-interaction statistics reached 508; counted by distinct edges it is 506.
for (s in names(SETTINGS)) {
  x <- unique(as.data.table(read_parquet(file.path(data.dir, paste0("score_", s, ".parquet")))))
  if (is.null(lrm.keep)) lrm.keep <- x[, .N, by = LRM][N >= MIN_LRM_EDGES, LRM]
  x <- x[LRM %in% lrm.keep]
  ed <- if (is.null(ed)) x else merge(ed, x, by = c("edge", "LRM"))
}
stopifnot(!anyDuplicated(ed, by = c("edge", "LRM")))

## ---- depth of each edge -----------------------------------------------------
el <- as.data.table(read_parquet(file.path(data.dir, "edge_list.parquet")))
ed <- merge(ed, el, by = "edge")
meta <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
                                   col_select = c("cell", "nCount_Xenium", "nFeature_Xenium")))
setnames(meta, c("cell", "nCount", "nFeature"))
nc <- setNames(meta$nCount, meta$cell)
nf <- setNames(meta$nFeature, meta$cell)
stopifnot(!anyNA(nc[ed$SendingCell]), !anyNA(nc[ed$ReceivingCell]))

n.before <- nrow(ed)
ed <- ed[nc[SendingCell] > 0 & nc[ReceivingCell] > 0]
ed[, `:=`(lcount   = log10(sqrt(nc[SendingCell] * nc[ReceivingCell])),
          lfeature = log10(sqrt(nf[SendingCell] * nf[ReceivingCell])))]
message(sprintf("[10] %s (edge, LRM) rows across %d interactions; %s dropped for a zero-count endpoint",
                format(nrow(ed), big.mark = ","), uniqueN(ed$LRM),
                format(n.before - nrow(ed), big.mark = ",")))

pct <- function(v) frank(v, ties.method = "average") / length(v)
for (s in names(SETTINGS)) ed[, (paste0("p_", s)) := pct(get(s)), by = LRM]

## ---- variance partition -----------------------------------------------------
r2 <- function(y, X) {
  fit <- .lm.fit(cbind(1, X), y)
  1 - sum(fit$residuals^2) / sum((y - mean(y))^2)
}
partition <- function(y, lc, lf) {
  Bc <- ns(lc, df = SPLINE_DF); Bf <- ns(lf, df = SPLINE_DF)
  rc <- r2(y, Bc); rf <- r2(y, Bf); rb <- r2(y, cbind(Bc, Bf))
  c(r2_count = rc, r2_feature = rf, r2_both = rb,
    unique_count = rb - rf, unique_feature = rb - rc,
    shared = rc + rf - rb, unexplained = 1 - rb)
}

pooled <- rbindlist(lapply(names(SETTINGS), function(s) {
  y <- ed[[paste0("p_", s)]]
  p <- partition(y, ed$lcount, ed$lfeature)
  data.table(setting = s,
             rho_count   = cor(ed$lcount,   y, method = "spearman"),
             rho_feature = cor(ed$lfeature, y, method = "spearman"),
             r2_count_linear = cor(ed$lcount, y)^2,
             t(p))
}))
fwrite(pooled, file.path(inter.dir, "s10_depth_variance_partition.csv"))

## Within each interaction. This is the figure's headline partition: each
## interaction has its own depth curve, so one pooled curve under-counts depth
## (norm x product: 32% pooled vs 51% median within interactions). Summarised
## as the plain mean across interactions, so each interaction counts once, as
## in every other per-interaction statistic in Figure 3; the mean of the parts
## still sums to 1, and it sits within 0.01 of the median. Weighting by edges
## instead gives 36%, because the largest interactions depend least on depth.
by_lrm <- ed[, {
  out <- lapply(names(SETTINGS), function(s) {
    y <- get(paste0("p_", s))
    data.table(setting = s,
               rho_count = cor(lcount, y, method = "spearman"),
               t(partition(y, lcount, lfeature)))
  })
  c(list(n = .N), rbindlist(out))
}, by = LRM]
fwrite(by_lrm, file.path(inter.dir, "s10_depth_variance_by_lrm.csv"))
within <- by_lrm[, lapply(.SD, mean), by = setting,
                 .SDcols = c("r2_both", "unique_count", "unique_feature", "shared", "unexplained")]

## ---- summary ----------------------------------------------------------------
message("\n[10] ===== variance in within-interaction percentile explained by depth (pooled) =====")
for (i in seq_len(nrow(pooled))) with(pooled[i], message(sprintf(
  "  %-13s rho(count) %+.2f  rho(feature) %+.2f | R2 count %.3f (linear %.3f)  feature %.3f  both %.3f | unique count %.3f  unique feature %.3f  shared %.3f",
  setting, rho_count, rho_feature, r2_count, r2_count_linear, r2_feature, r2_both,
  unique_count, unique_feature, shared)))
message("\n[10] ===== within each interaction (n = ", uniqueN(by_lrm$LRM), " interactions) =====")
for (s in names(SETTINGS)) {
  v <- by_lrm[setting == s]; w <- within[setting == s]
  message(sprintf("  %-13s rho(count) median %+.2f, negative in %d | R2 both: median %.3f [IQR %.3f-%.3f], mean %.3f (unique count %.3f, shared %.3f, unique feature %.3f)",
                  s, median(v$rho_count), sum(v$rho_count < 0), median(v$r2_both),
                  quantile(v$r2_both, .25), quantile(v$r2_both, .75),
                  w$r2_both, w$unique_count, w$shared, w$unique_feature))
}


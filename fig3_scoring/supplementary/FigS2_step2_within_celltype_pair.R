## fig3_scoring/supplementary/FigS2_step2_within_celltype_pair.R
## Additional file 1: Fig. S2, step 2 of 3 (tables only; panels in step 3).
## Does transcript count still separate raw and normalized scoring when the
## cell types are held fixed? Edges are compared only with edges of the same
## sender-receiver cell-type pair (Vector Type). Supports Fig. S2C, D and the
## Fig. 3 paragraph 4 of Results.
## Definitions are those of Fig. 3E(iii): fixed 150,000-edge sample,
## raw x product and norm x product, 506 LRMs with >= 200 sampled edges,
## percentile within LRM, "ranked higher under raw" = p_raw > p_norm, transcript
## count = geometric mean nCount of the two cells, pairs with >= 1,000 edges,
## doublet and low-count types excluded.
##   1. fraction ranked higher under raw against transcript count relative to
##      the median of the same pair (log2), pooled over pairs   -> Fig. S2C
##   2. per pair, Spearman correlation of transcript count with
##      (p_raw - p_norm)                                         -> Fig. S2D
##   3. variance in (p_raw - p_norm) associated with the pair, with transcript
##      count (natural spline, 4 df) and with both
## Input : fig3_scoring/data/score_{raw,norm}_product.parquet, edge_list.parquet;
##         shared/cell_meta.parquet
## Output: fig3_scoring/tables/s13_within_pair_curve.csv, s13_within_pair_rho.csv,
##         s13_variance_partition.csv, s13_report.txt
## Time  : about 2 minutes

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2); library(splines)})
setDTthreads(8)
set.seed(1)

data.dir  <- block_dir("fig3_scoring", "data")
inter.dir <- block_dir("fig3_scoring", "tables")

MIN_LRM_EDGES <- 200L
MIN_VT_EDGES  <- 1000L
RED <- "#D55E00"

project_theme <- theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        strip.background = element_blank())

## ---- edges, exactly as fig3E_iii_calibration.R ---------------------------------------------
ed <- NULL
for (s in c("raw_product", "norm_product")) {
  x <- unique(as.data.table(read_parquet(file.path(data.dir, paste0("score_", s, ".parquet")))))
  ed <- if (is.null(ed)) x[, c("edge", "LRM", s), with = FALSE]
        else merge(ed, x[, c("edge", "LRM", s), with = FALSE], by = c("edge", "LRM"))
}
el <- as.data.table(read_parquet(file.path(data.dir, "edge_list.parquet")))
cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
                                 col_select = c("cell", "Type.6", "nCount_Xenium")))
setnames(cm, "nCount_Xenium", "nCount")
nc  <- setNames(cm$nCount, cm$cell)
typ <- setNames(cm$Type.6, cm$cell)
ed <- merge(ed, el, by = "edge")
ed <- ed[nc[SendingCell] > 0 & nc[ReceivingCell] > 0]
ed[, depth := sqrt(nc[SendingCell] * nc[ReceivingCell])]
ed <- ed[LRM %in% ed[, .N, by = LRM][N >= MIN_LRM_EDGES, LRM]]
pct <- function(v) frank(v, ties.method = "average") / length(v)
ed[, `:=`(p_raw = pct(raw_product), p_norm = pct(norm_product)), by = LRM]
ed[, `:=`(raw_higher = p_raw > p_norm, d = p_raw - p_norm)]
n_lrm <- uniqueN(ed$LRM)

## ---- Vector Types --------------------------------------------------------------
ed[, `:=`(s.type = typ[SendingCell], r.type = typ[ReceivingCell])]
bad <- "Doublet|LowCount|Low-Count"
ed <- ed[!is.na(s.type) & !is.na(r.type) & !grepl(bad, s.type) & !grepl(bad, r.type)]
ed[, vt := paste(s.type, r.type, sep = " to ")]
keep <- ed[, .N, by = vt][N >= MIN_VT_EDGES, vt]
ed <- ed[vt %in% keep]
message(sprintf("[FigS2 step 2] %s (edge, LRM) rows, %d LRMs, %d Vector Types",
                format(nrow(ed), big.mark = ","), n_lrm, length(keep)))

## ---- 1. transcript count relative to the pair's median -------------------------
ed[, rel := log2(depth / median(depth)), by = vt]
BR <- seq(-2, 2, by = 0.25)
ed[, bin := cut(rel, BR, include.lowest = TRUE, labels = FALSE)]
mids <- (head(BR, -1) + tail(BR, -1)) / 2
pooled <- ed[!is.na(bin), .(frac = mean(raw_higher), n = .N), by = bin][order(bin)]
pooled[, rel := mids[bin]]
per_vt <- ed[!is.na(bin), .(frac = mean(raw_higher), n = .N), by = .(vt, bin)][n >= 50]
band <- per_vt[, .(q25 = quantile(frac, 0.25), q75 = quantile(frac, 0.75), n_vt = .N), by = bin]
curve <- merge(pooled, band, by = "bin")[n >= 1000 & n_vt >= 20][order(rel)]
fwrite(curve, file.path(inter.dir, "s13_within_pair_curve.csv"))

## ---- 2. per-pair correlation ---------------------------------------------------
rho <- ed[, .(rho = cor(depth, d, method = "spearman"), n = .N,
              frac_raw = mean(raw_higher), depth_med = median(depth)), by = vt]
fwrite(rho[order(-rho)], file.path(inter.dir, "s13_within_pair_rho.csv"))

## ---- 3. variance partition of (p_raw - p_norm) ---------------------------------
ed[, ld := log10(depth)]
X <- ns(ed$ld, df = 4)
tss <- sum((ed$d - mean(ed$d))^2)
## pair alone: between-pair sum of squares
ed[, d_vt := mean(d), by = vt]
r2_vt <- sum((ed$d_vt - mean(ed$d))^2) / tss
## transcript count alone
r2_depth <- summary(lm(ed$d ~ X))$r.squared
## both: pair as fixed effect (Frisch-Waugh: demean d and the spline basis within pair)
Xd <- as.data.table(X); setnames(Xd, paste0("b", seq_len(ncol(Xd))))
Xd[, vt := ed$vt]
bcols <- setdiff(names(Xd), "vt")
## demean in place with := so rows stay in the order of ed (a grouped lapply
## would return them sorted by pair and misalign them with dw)
Xd[, (bcols) := lapply(.SD, function(v) v - mean(v)), by = vt, .SDcols = bcols]
Xw <- Xd[, ..bcols]
dw <- ed$d - ed$d_vt
r2_within <- summary(lm(dw ~ as.matrix(Xw) - 1))$r.squared   # share of within-pair variance
r2_both <- r2_vt + (1 - r2_vt) * r2_within
part <- data.table(
  measure = c("cell-type pair alone", "transcript count alone", "both",
              "transcript count, within pair (share of within-pair variance)",
              "unique to transcript count", "unique to cell-type pair", "shared"),
  r2 = c(r2_vt, r2_depth, r2_both, r2_within,
         r2_both - r2_vt, r2_both - r2_depth, r2_vt + r2_depth - r2_both))
fwrite(part, file.path(inter.dir, "s13_variance_partition.csv"))

## ---- report ----------------------------------------------------------------------
sink(file.path(inter.dir, "s13_report.txt"))
cat(sprintf("rows %d | LRMs %d | Vector Types %d\n", nrow(ed), n_lrm, length(keep)))
cat(sprintf("overall fraction ranked higher under raw: %.3f\n", mean(ed$raw_higher)))
cat("\nwithin-pair curve (transcript count relative to the pair's median, log2):\n")
print(curve[, .(rel, frac = round(frac, 3), q25 = round(q25, 3), q75 = round(q75, 3), n, n_vt)])
cat(sprintf("\nper-pair Spearman(transcript count, p_raw - p_norm): median %.3f, IQR %.3f to %.3f, positive in %d of %d pairs (%.1f%%)\n",
            median(rho$rho), quantile(rho$rho, 0.25), quantile(rho$rho, 0.75),
            sum(rho$rho > 0), nrow(rho), 100 * mean(rho$rho > 0)))
cat("\nvariance in (p_raw - p_norm):\n"); print(part[, .(measure, r2 = round(r2, 3))])
sink()
cat(readLines(file.path(inter.dir, "s13_report.txt")), sep = "\n")


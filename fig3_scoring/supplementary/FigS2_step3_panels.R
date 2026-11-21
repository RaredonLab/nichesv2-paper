## fig3_scoring/supplementary/FigS2_step3_panels.R
## Additional file 1: Fig. S2, step 3 of 3. Transcript count and score under each
## scoring setting (supports the Fig. 3E paragraph of Results).
##   A  median score percentile within each LRM against the transcript count of
##      an edge's two cells (geometric mean, log scale), one line per setting.
##      Raw vermillion, normalized bluish green; product solid, minimum dashed;
##      shading = interquartile range, product settings only
##   B  variance in score percentile associated with transcript count, within
##      each LRM, averaged over LRMs (from step 1)
##   C  Fig. 3E(iii) with cell type held fixed (from step 2)
##   D  per-pair correlation of transcript count with the raw-minus-normalized
##      percentile (from step 2)
## Same edges and LRMs as step 1. Run steps 1 and 2 first.
## Input : fig3_scoring/data/score_<setting>.parquet (4), edge_list.parquet;
##         shared/cell_meta.parquet; fig3_scoring/tables/s10_*, s13_*
## Output: fig3_scoring/supplementary/FigS2/FigS2A_..., FigS2B_..., FigS2C_..., FigS2D_..., FigS2_...png
## Time  : about 2 minutes
## The published Fig. S2 is FigS2_transcript_count_vs_score.png.

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2); library(patchwork)})
setDTthreads(8)

data.dir  <- block_dir("fig3_scoring", "data")
inter.dir <- block_dir("fig3_scoring", "tables")
out.dir   <- block_dir("fig3_scoring", "supplementary", "FigS2")

SETTINGS <- c(raw_product = "raw x product", raw_minimum = "raw x minimum",
              norm_product = "norm x product", norm_minimum = "norm x minimum")
COL <- c(raw_product = "#D55E00", raw_minimum = "#D55E00", norm_product = "#009E73", norm_minimum = "#009E73")
LTY <- c(raw_product = "solid", raw_minimum = "dashed", norm_product = "solid", norm_minimum = "dashed")
MIN_LRM_EDGES <- 200L
NB <- 30L

project_theme <- theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        strip.background = element_blank())

## ---- same edges as step 1 ------------------------------------------------------
lrm.keep <- NULL; ed <- NULL
for (s in names(SETTINGS)) {
  x <- unique(as.data.table(read_parquet(file.path(data.dir, paste0("score_", s, ".parquet")))))
  if (is.null(lrm.keep)) lrm.keep <- x[, .N, by = LRM][N >= MIN_LRM_EDGES, LRM]
  x <- x[LRM %in% lrm.keep]
  ed <- if (is.null(ed)) x else merge(ed, x, by = c("edge", "LRM"))
}
el <- as.data.table(read_parquet(file.path(data.dir, "edge_list.parquet")))
cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
                                 col_select = c("cell", "Type.6", "nCount_Xenium")))
setnames(cm, "nCount_Xenium", "nCount")
nc <- setNames(cm$nCount, cm$cell)
ed <- merge(ed, el, by = "edge")
ed <- ed[nc[SendingCell] > 0 & nc[ReceivingCell] > 0]
ed[, depth := sqrt(nc[SendingCell] * nc[ReceivingCell])]
pct <- function(v) frank(v, ties.method = "average") / length(v)
for (s in names(SETTINGS)) ed[, (s) := pct(get(s)), by = LRM]
message(sprintf("[S2] %s (edge, LRM) rows, %d LRMs", format(nrow(ed), big.mark = ","), uniqueN(ed$LRM)))

## ---- a: binned medians --------------------------------------------------------
br <- 10^seq(log10(quantile(ed$depth, 0.005)), log10(quantile(ed$depth, 0.995)), length.out = NB + 1)
ed[, bin := cut(depth, br, include.lowest = TRUE, labels = FALSE)]
long <- melt(ed[!is.na(bin), c("bin", "depth", names(SETTINGS)), with = FALSE],
             id.vars = c("bin", "depth"), variable.name = "setting", value.name = "p")
curve <- long[, .(depth = exp(mean(log(depth))), med = median(p),
                  q25 = quantile(p, 0.25), q75 = quantile(p, 0.75), n = .N), by = .(setting, bin)]
curve <- curve[n >= 1000]
fwrite(curve, file.path(out.dir, "FigS2A_binned_medians.csv"))
curve[, setting := factor(setting, levels = names(SETTINGS))]

pa <- ggplot(curve, aes(depth, med, colour = setting, linetype = setting)) +
  geom_ribbon(data = curve[setting %in% c("raw_product", "norm_product")],
              aes(ymin = q25, ymax = q75, fill = setting), colour = NA, alpha = 0.15, show.legend = FALSE) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "black", linewidth = 0.3) +
  geom_line(linewidth = 1) +
  scale_x_log10(breaks = c(30, 50, 100, 200, 300, 500, 1000)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  ## identical name, breaks and labels on colour and linetype, or ggplot draws
  ## two legends with mismatched entries
  scale_colour_manual(values = COL, breaks = names(SETTINGS), labels = unname(SETTINGS), name = NULL) +
  scale_fill_manual(values = COL) +
  scale_linetype_manual(values = LTY, breaks = names(SETTINGS), labels = unname(SETTINGS), name = NULL) +
  labs(x = "transcripts per cell of the edge's two cells (geometric mean)",
       y = "score percentile within LRM\n(median)") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  project_theme + theme(legend.position = "bottom", legend.key.width = unit(2, "lines"))

## ---- b: variance associated with transcript count ----------------------------
by_lrm <- fread(file.path(inter.dir, "s10_depth_variance_by_lrm.csv"))
stopifnot(uniqueN(by_lrm$LRM) == uniqueN(ed$LRM))
var <- by_lrm[, .(r2 = mean(r2_both)), by = setting]
var[, setting := factor(setting, levels = rev(names(SETTINGS)))]
pb <- ggplot(var, aes(r2, setting, fill = setting)) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * r2)), hjust = -0.2, family = "Helvetica", size = 4) +
  scale_fill_manual(values = c(raw_product = "#D55E00", raw_minimum = "#F2B08A",
                               norm_product = "#009E73", norm_minimum = "#8CD3BC"), guide = "none") +
  scale_y_discrete(labels = SETTINGS) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.62), expand = c(0, 0)) +
  labs(x = "variance in score percentile associated with\ntranscript count (mean within LRM)", y = NULL) +
  project_theme

## ---- c, d: within cell-type pairs (from step 2), styled like Fig. 3E(iii) -------------
GREEN <- "#009E73"; RED <- "#D55E00"; INK <- "#1a1a17"
cur <- fread(file.path(inter.dir, "s13_within_pair_curve.csv"))
rho <- fread(file.path(inter.dir, "s13_within_pair_rho.csv"))
pc <- ggplot(cur, aes(2^rel, frac)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey85", linewidth = 0.4) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey85", linewidth = 0.4) +
  geom_line(colour = INK, linewidth = 0.7, linetype = "dashed") +
  geom_point(aes(fill = frac), shape = 21, size = 3, colour = "white", stroke = 0.3) +
  scale_fill_gradient2(low = GREEN, mid = "grey88", high = RED, midpoint = 0.5,
                       limits = c(0, 1), breaks = c(0, 0.5, 1), name = "fraction ranked\nhigher under raw") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("1/4", "1/2", "1", "2", "4")) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", "", "0.5", "", "1")) +
  labs(x = "transcripts per cell (geometric mean of the pair),\nrelative to the median of the same cell-type pair",
       y = "fraction of edges ranked\nhigher under raw x product") +
  project_theme
lab <- sprintf("median %.2f\npositive in %d of %d pairs", median(rho$rho), sum(rho$rho > 0), nrow(rho))
pd <- ggplot(rho, aes(rho)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "grey70", colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = median(rho$rho), linetype = "dashed", colour = INK, linewidth = 0.6) +
  annotate("text", x = median(rho$rho) - 0.03, y = Inf, label = lab, hjust = 1, vjust = 1.3,
           size = 3.6, family = "Helvetica") +
  scale_x_continuous(limits = c(-0.05, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Spearman correlation across the edges of one cell-type pair:\ntranscripts per cell vs\n(raw x product percentile - norm x product percentile)",
       y = "number of cell-type pairs") +
  project_theme

ggsave(file.path(out.dir, "FigS2A_score_vs_transcript_count.png"), pa, width = 7, height = 5.2, dpi = 300, bg = "white")
ggsave(file.path(out.dir, "FigS2B_variance_by_setting.png"), pb, width = 6, height = 3.6, dpi = 300, bg = "white")
ggsave(file.path(out.dir, "FigS2C_within_celltype_pair.png"), pc, width = 7, height = 5.2, dpi = 300, bg = "white")
ggsave(file.path(out.dir, "FigS2D_within_pair_correlation.png"), pd, width = 6, height = 5.2, dpi = 300, bg = "white")
fig <- ((pa | pb) + plot_layout(widths = c(1.25, 1))) / ((pc | pd) + plot_layout(widths = c(1.25, 1))) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = "Helvetica", face = "bold", size = 14))
ggsave(file.path(out.dir, "FigS2_transcript_count_vs_score.png"), fig, width = 13.5, height = 11.2, dpi = 300, bg = "white")
message("wrote ", out.dir)

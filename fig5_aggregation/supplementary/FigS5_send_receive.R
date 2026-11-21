## fig5_aggregation/supplementary/FigS5_send_receive.R
## Additional file 1: Fig. S5. Most cells only send or only receive a given LRM
## (cited in the Fig. 5B paragraph of Results).
##   A-C  per-cell outgoing vs incoming score for three more LRMs, drawn as Fig. 5B
##        (top sending and top receiving cell types colored, from 01)
##   D    for every LRM, the fraction of cells with any signal for it that only sent
##        or only received it; dashed line = pooled over all cell-LRM pairs;
##        Hgf-Met and A-C marked. Homophilic LRMs (ligand gene = receptor gene) are
##        at 0% by construction.
## Doublet and low-count types excluded throughout.
## Input : shared/agg_edge.parquet, cell_meta.parquet; fig5_aggregation/data/lrm_directionality.parquet
## Output: fig5_aggregation/supplementary/FigS5/FigS5_send_receive.{png,pdf}
## Time  : about 30 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2); library(patchwork)
                  library(dplyr)}); setDTthreads(6)
source("fig5_aggregation/_style.R")
D   <- block_dir("fig5_aggregation", "data")
OUT <- file.path(block_dir("fig5_aggregation", "supplementary", "FigS5"), "FigS5_send_receive")

rk <- as.data.table(read_parquet(file.path(D, "lrm_directionality.parquet")))
cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select = c("cell", "Type.6")))
SET <- c("Il18|Il18rap", "Dll4|Notch3", "Lpl|Lrp2")
EX  <- c("Hgf|Met", SET)
disp <- function(l) gsub("|", "-", l, fixed = TRUE)
BASE <- 6.5                                  # printed pt (rendered 1:1 at 170 mm)
th <- theme_classic(base_size = BASE, base_family = "Helvetica") +
  theme(axis.text = element_text(colour = INK), axis.title = element_text(colour = INK),
        axis.line = element_line(colour = INK, linewidth = 0.3),
        axis.ticks = element_line(colour = INK, linewidth = 0.3),
        plot.title = element_text(size = BASE + 0.5, face = "plain", hjust = 0),
        plot.margin = margin(2, 4, 2, 2))

## ---- A-C: per-cell scatter --------------------------------------------------
agg <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"),
        col_select = c("cell", "LRM", "score.out.sum", "score.in.sum")))[LRM %in% EX]
agg[cm, Type.6 := i.Type.6, on = "cell"]
agg <- agg[!is_excluded(Type.6) & (score.out.sum > 0 | score.in.sum > 0)]

make_scatter <- function(L) {
  ST <- rk[LRM == L, top_sender]; RT <- rk[LRM == L, top_receiver]
  d <- agg[LRM == L]
  d[, `:=`(lo = log1p(score.out.sum), li = log1p(score.in.sum))]
  ls <- paste0(ST, " (top sender)"); lr <- paste0(RT, " (top receiver)")
  d[, role := factor(fifelse(Type.6 == ST, ls, fifelse(Type.6 == RT, lr, "other cell types")),
                     levels = c("other cell types", ls, lr))]
  setorder(d, role)
  only <- 100 * d[, mean(score.out.sum == 0 | score.in.sum == 0)]
  lim <- max(d$lo, d$li)
  ggplot(d, aes(lo, li, colour = role)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey35", linewidth = 0.25) +
    geom_point(size = 0.15, alpha = 0.35) +
    scale_colour_manual(values = setNames(c("grey70", COL_OUT, COL_IN), levels(d$role)), name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.2, alpha = 1))) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim)) +
    labs(title = sprintf("%s\n%.0f%% only sent or only received", disp(L), only),
         x = "outgoing, ln(1 + summed score)", y = "incoming, ln(1 + summed score)") +
    th + theme(legend.position = "bottom", legend.justification = "left",
               legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(0.5, "lines"),
               legend.text = element_text(size = BASE - 0.5))
}
pA <- lapply(SET, make_scatter)

## ---- D: per-LRM fraction of cells that only send or only receive ------------
excl_cells <- cm[is_excluded(Type.6), cell]
fr <- open_dataset(file.path(SHARED, "agg_edge.parquet")) |>
  select(cell, LRM, score.out.sum, score.in.sum) |>
  filter(score.out.sum > 0 | score.in.sum > 0, !(cell %in% excl_cells)) |>
  group_by(LRM) |>
  summarise(n = n(), n_one = sum(as.integer(score.out.sum == 0 | score.in.sum == 0))) |>
  collect() |> as.data.table()
fr[, frac := n_one / n]
pooled <- fr[, sum(n_one) / sum(n)]
cat(sprintf("LRMs %d | pooled only-send-or-receive = %.1f%% | per-LRM median %.1f%%\n",
            nrow(fr), 100 * pooled, 100 * median(fr$frac)))
print(fr[LRM %in% EX])
## Homophilic LRMs (ligand gene == receptor gene): every edge scores the same in
## both directions, so every cell both sends and receives -> 0% by construction.
lg <- tstrsplit(fr$LRM, "|", fixed = TRUE); fr[, homo := lg[[1]] == lg[[2]]]
cat("homophilic LRMs:", fr[homo == TRUE, paste(LRM, collapse = ", ")], "\n")
## Example LRMs: triangles on the axis, labels in two staggered rows below it
## (two of them lie 0.2 percentage points apart), each joined to its triangle.
mk <- fr[LRM %in% EX][order(frac)][, lab := disp(LRM)]
## two lowest go left of the cluster, two highest go right; two rows on each side
mk[, `:=`(row = rep(c(1, 2), length.out = .N), side = rep(c(1, 1, 0, 0), length.out = .N))]
YT <- -2; mk[, ylab := fifelse(row == 1, -8, -15)]
mk[, xlab := fifelse(side == 1, 100 * min(frac) - 4, 100 * max(frac) + 4)]
pD <- ggplot(fr, aes(100 * frac)) +
  geom_histogram(binwidth = 2.5, boundary = 0, fill = "grey75", colour = "grey35", linewidth = 0.2) +
  annotate("segment", x = 100 * pooled, xend = 100 * pooled, y = 0, yend = Inf,   # stops at the axis
           linetype = "dashed", colour = INK, linewidth = 0.35) +
  geom_segment(data = mk, aes(x = 100 * frac, xend = xlab, y = YT, yend = ylab), linewidth = 0.2, colour = INK) +
  geom_point(data = mk, aes(x = 100 * frac, y = YT), shape = 17, size = 1.3, colour = INK) +
  geom_text(data = mk, aes(x = xlab, y = ylab, label = lab, hjust = side), vjust = 0.5,
            size = (BASE - 0.5) / .pt, family = "Helvetica") +
  annotate("text", x = 3.5, y = fr[frac < 0.025, .N] + 2, hjust = 0, vjust = 0, size = (BASE - 0.5) / .pt,
           family = "Helvetica", label = sprintf("%d homophilic LRMs (ligand = receptor gene)", fr[homo == TRUE, .N])) +
  annotate("text", x = 100 * pooled, y = Inf, vjust = 1.2, hjust = 1.05, size = (BASE - 0.5) / .pt,
           family = "Helvetica", label = sprintf("all cell-LRM pairs: %.0f%%", 100 * pooled)) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  scale_y_continuous(breaks = seq(0, 75, 25), expand = expansion(mult = c(0.25, 0.05))) +
  labs(title = sprintf("All %d LRMs", nrow(fr)),
       x = "cells that only sent or only received the LRM (% of cells with any signal for it)",
       y = "number of LRMs") + th

## ---- assemble at 170 mm -----------------------------------------------------
fig <- (pA[[1]] | pA[[2]] | pA[[3]]) / pD +
  plot_layout(heights = c(1.25, 0.75)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.margin = margin(2, 2, 2, 2))) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = "Helvetica"))
W <- 170; H <- 140
ggsave(paste0(OUT, ".png"), fig, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(paste0(OUT, ".pdf"), fig, width = W, height = H, units = "mm", useDingbats = FALSE)
message("DONE S5")

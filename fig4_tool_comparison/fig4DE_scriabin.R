## fig4_tool_comparison/fig4DE_scriabin.R
## Fig. 4D, E: NICHESv2 vs Scriabin on the islet data, from the tables of 07 and 08.
##   D  panelD_scatter  per-edge log1p score, NICHESv2 (x) vs Scriabin (y), a random
##                      40,000 of the edges (set.seed(1))
##      panelD_hist     per-LRM Spearman correlation (LRMs with >= 30 edges)
##   E  panelE_heatmap_nichesv2 / _scriabin  signal per cell-type pair, scaled 0-1
##                      on log1p; x = RECEIVING type, y = SENDING type
##      panelE_scatter  per cell-type pair, log1p total signal
##      panelE_topbar   the 20 LRMs with the largest NICHESv2 score sum
## No titles or axis titles (added in Illustrator).
## Input : fig4_tool_comparison/data/scriabin/{concordance_edges,celltype_comm}.parquet
## Output: fig4_tool_comparison/panels/panelD_*.png, panelE_*.png (600 dpi)
## Time  : about 20 seconds

source("config/paths.R")
suppressMessages({library(arrow); library(data.table); library(ggplot2)})

set.seed(1)   # panelD_scatter subsamples 40,000 edges -- keep it reproducible

FP <- block_dir("fig4_tool_comparison", "panels")
SD <- block_dir("fig4_tool_comparison", "data", "scriabin")
BLUE <- "#4C9BD4"
pure <- theme(plot.title = element_blank(), axis.title = element_blank(),
              axis.text = element_text(colour = "black"))
savep <- function(p, name, w, h)
  ggsave(file.path(FP, paste0(name, ".png")), p, width = w, height = h, dpi = 600)

## ---- Panel D: per-edge scatter + per-LRM Spearman histogram ----
res <- as.data.table(read_parquet(file.path(SD, "concordance_edges.parquet")))
samp <- res[sample(.N, min(.N, 40000))]
p_d1 <- ggplot(samp, aes(log1p(nichesv2), log1p(scriabin))) +
  geom_point(alpha = 0.15, size = 0.5, colour = BLUE) + theme_bw(base_size = 17) + pure
savep(p_d1, "panelD_scatter", 6, 3)

per <- res[, .(rho = if (.N >= 30) cor(rank(nichesv2), rank(scriabin)) else NA_real_),
           by = LRM][!is.na(rho)]
p_d2 <- ggplot(per, aes(rho)) + geom_histogram(bins = 30, fill = BLUE, colour = "white") +
  theme_bw(base_size = 17) + pure
savep(p_d2, "panelD_hist", 6, 3)

## ---- Panel E: cell-type communication heatmaps, concordance, top mechanisms ----
## NOTE the axis mapping: aes(rtype, stype) -> x = RECEIVING type, y = SENDING type.
m <- as.data.table(read_parquet(file.path(SD, "celltype_comm.parquet")))
lvl <- sort(unique(c(m$stype, m$rtype)))
m[, `:=`(stype = factor(stype, lvl), rtype = factor(rtype, lvl))]
rel01 <- function(x) { v <- log1p(x); (v - min(v)) / (max(v) - min(v)) }
m[, `:=`(nv_rel = rel01(nichesv2), sc_rel = rel01(scriabin))]
hm <- function(col) ggplot(m, aes(rtype, stype, fill = get(col))) + geom_tile() +
  scale_fill_viridis_c(limits = c(0, 1), name = "relative\nsignal") +
  theme_minimal(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + pure
savep(hm("nv_rel"), "panelE_heatmap_nichesv2", 6.6, 3.7)
savep(hm("sc_rel"), "panelE_heatmap_scriabin", 6.6, 3.7)

p_cc <- ggplot(m, aes(log1p(nichesv2), log1p(scriabin))) +
  geom_point(alpha = 0.6, colour = BLUE) + theme_bw(base_size = 17) + pure
savep(p_cc, "panelE_scatter", 6, 3)

nv.lrm <- res[, .(score = sum(nichesv2)), by = LRM][order(-score)][1:20]
p_top <- ggplot(nv.lrm, aes(reorder(LRM, score), score)) + geom_col(fill = BLUE) +
  coord_flip() + theme_bw(base_size = 14) + pure
savep(p_top, "panelE_topbar", 6, 3.2)

cat("wrote panelD_scatter, panelD_hist, panelE_heatmap_nichesv2,",
    "panelE_heatmap_scriabin, panelE_scatter, panelE_topbar\n")

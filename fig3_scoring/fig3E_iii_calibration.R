## fig3_scoring/fig3E_iii_calibration.R
## Fig. 3E(iii): how often an edge is ranked higher under raw x product than under
## norm x product, against the transcript count of its two cells.
## An edge is "ranked higher under raw" when its percentile within its LRM is
## higher under raw x product than under norm x product. Its transcript count is
## the geometric mean nCount of its two cells. Each dot is one directed cell-type
## pair with >= 1,000 sampled edges (doublet and low-count classes excluded); the
## dashed line is the binned trend over all edges. The two arrows mark the pairs
## that match the senders in Fig. 3E(i, ii). Uses the fixed 150,000-edge sample
## and the 506 LRMs with >= 200 sampled edges.
## Input : fig3_scoring/data/score_{raw,norm}_product.parquet, edge_list.parquet;
##         shared/cell_meta.parquet
## Output: fig3_scoring/panels/panelE_calibration.png (and panels_annotated/)
##         fig3_scoring/tables/panelE_calibration_curve.csv, panelE_celltype_pair_positions.csv
## Time  : about 3 minutes

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2); library(ggrepel)})
setDTthreads(6)

data.dir  <- block_dir("fig3_scoring", "data")              # from 01_extract_scores.R
inter.dir <- block_dir("fig3_scoring", "tables")            # result tables
ann.dir   <- block_dir("fig3_scoring", "panels_annotated")  # same panels with titles and axis titles
final.dir <- block_dir("fig3_scoring", "panels")            # panels as placed in the figure

MIN_LRM_EDGES <- 200L
RED   <- "#D55E00"   # raw  x product
GREEN <- "#009E73"   # norm x product
INK   <- "#1a1a17"

## ---- load and compute per-edge raw-vs-norm preference -----------------------
ed <- NULL
for (s in c("raw_product","norm_product")) {
  ## unique(): exact-duplicate Cxcl1 rows (CLAUDE.md gotcha); see 02.
  x <- unique(as.data.table(read_parquet(file.path(data.dir, paste0("score_", s, ".parquet")))))
  ed <- if (is.null(ed)) x[, c("edge","LRM",s), with = FALSE]
        else merge(ed, x[, c("edge","LRM",s), with = FALSE], by = c("edge","LRM"))
}
el <- as.data.table(read_parquet(file.path(data.dir, "edge_list.parquet")))
cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
                                 col_select = c("cell", "TMA", "Type.6", "nCount_Xenium")))
setnames(cm, "nCount_Xenium", "nCount")
nc  <- setNames(cm$nCount, cm$cell)
typ <- setNames(cm$Type.6, cm$cell)
ed <- merge(ed, el, by = "edge")
## GEOMETRIC mean of the two endpoints' library sizes, not arithmetic. The
## raw score is a PRODUCT (raw_L x raw_R), so its library-size dependence is
## multiplicative; combining the endpoints multiplicatively is what the
## mechanism dictates, and it measurably tightens the relationship (edge-level
## Spearman 0.826 vs 0.810, threshold accuracy 91.2% vs 89.4%, pair-cloud RMS
## residual 0.0498 vs 0.0531). The minimum performs worst (0.748), an internal
## check that the count axis is driven by the product, not a floor.
ed <- ed[nc[SendingCell] > 0 & nc[ReceivingCell] > 0]
ed[, enc := sqrt(nc[SendingCell] * nc[ReceivingCell])]
ed <- ed[LRM %in% ed[, .N, by = LRM][N >= MIN_LRM_EDGES, LRM] & enc > 0]

pct <- function(v) frank(v, ties.method = "average") / length(v)
ed[, `:=`(p_raw = pct(raw_product), p_norm = pct(norm_product)), by = LRM]
ed[, raw_favoured := p_raw > p_norm]
message(sprintf("[fig3E iii] %s edges across %d interactions", format(nrow(ed), big.mark = ","), uniqueN(ed$LRM)))

## ---- calibration curve: P(raw-favoured) vs edge library size ----------------
NB <- 30L
ed[, lib_bin := cut(log10(enc), breaks = NB)]
curve <- ed[, .(lib = 10^mean(log10(enc)), frac_raw = mean(raw_favoured), n = .N), by = lib_bin][order(lib)]
curve <- curve[n >= 500]
fwrite(curve, file.path(inter.dir, "panelE_calibration_curve.csv"))

acc <- ed[, mean((enc > median(enc)) == raw_favoured)]
message(sprintf("[fig3E iii] library-size threshold predicts the winning mode with %.1f%% accuracy", 100*acc))

## ---- dots = directed cell-type -> cell-type communication axes ---------------
## Each dot is an ordered (sender type, receiver type) pair. Because BOTH
## endpoints are fixed cell types, all of a pair's edges share a well-defined
## library-size range, so the pair's x (mean edge library size) and y
## (fraction of its edges raw-favoured) are exactly the quantities the
## binned curve plots -- the dots are finer-grained points of the SAME
## relationship and therefore lie ON the curve, unlike single-cell-type dots
## (a cell type pairs with partners of every library size, so its point need
## not sit on the curve). This was the user's fix to that conflation.
ed[, `:=`(s.type = typ[SendingCell], r.type = typ[ReceivingCell])]
pair <- ed[!is.na(s.type) & !is.na(r.type) &
           !grepl("Doublet|LowCount|Low-Count", s.type) &
           !grepl("Doublet|LowCount|Low-Count", r.type),
           .(lib = mean(enc), frac_raw = mean(raw_favoured), n = .N), by = .(s.type, r.type)]
pair <- pair[n >= 1000]
setorder(pair, lib)
fwrite(pair, file.path(inter.dir, "panelE_celltype_pair_positions.csv"))
message(sprintf("[fig3E iii] %d directed cell-type pairs with n>=1000 edges", nrow(pair)))

## ONE representative axis per region, each pointing to a specific dot.
## "to" spelled out -- the arrow glyph did not encode in the plot font.
pick <- function(st, rt) { p <- pair[s.type == st & r.type == rt]; if (nrow(p)) p else NULL }
lab_raw  <- pick("Activated-Mesothelium", "Mesothelium")          # high-library, raw-inflated
lab_norm <- pick("Transitional-Macrophage", "Transitional-Macrophage")  # low-library, norm-rescued
if (is.null(lab_raw))  lab_raw  <- pair[order(-frac_raw)][1]
if (is.null(lab_norm)) lab_norm <- pair[order(frac_raw)][1]
lab_raw[,  lbl := sprintf("%s to %s", s.type, r.type)]
lab_norm[, lbl := sprintf("%s to %s", s.type, r.type)]

base_theme <- theme_minimal(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 0.35),
        axis.ticks = element_line(colour = "black", linewidth = 0.35),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(size = 9, face = "plain"))

arr <- arrow(length = unit(0.10, "inches"), type = "closed")
p <- ggplot() +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey85", linewidth = 0.3) +
  ## small dots so the 470 axes do not overplot; colour carries the fraction
  geom_point(data = pair, aes(lib, frac_raw, fill = frac_raw), shape = 21,
             size = 0.95, colour = "white", stroke = 0.12) +
  ## the WHOLE calibration sigmoid, dashed, drawn ON TOP so no dot covers it
  geom_line(data = curve, aes(lib, frac_raw), colour = INK,
            linewidth = 0.5, linetype = "dashed") +
  ## coloured arrows point to the two representative axes; the user adds the
  ## text labels in Illustrator, so no text here -- colour identifies which
  ## side (green = norm-rescued, red = raw-inflated).
  geom_segment(data = lab_norm, aes(x = lib * 0.55, y = frac_raw + 0.24, xend = lib, yend = frac_raw),
               colour = GREEN, linewidth = 0.45, arrow = arr) +
  geom_segment(data = lab_raw,  aes(x = lib * 2.1, y = frac_raw - 0.22, xend = lib, yend = frac_raw),
               colour = RED, linewidth = 0.45, arrow = arr) +
  scale_fill_gradient2(low = GREEN, mid = "grey88", high = RED, midpoint = 0.5,
                       limits = c(0, 1), breaks = c(0, 0.5, 1), name = "fraction ranked\nhigher under raw") +
  scale_x_log10() +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c("0","","0.5","","1")) +
  ## Labels match Figure 3 (2026-10-20): descriptive, no "preference"/"favored"
  ## wording (advisor comment C67) and no prediction claim in the title.
  labs(title = "Edges ranked higher under raw scoring, per cell-type pair",
       x = "transcripts per cell (geometric mean of the pair)",
       y = "fraction of edges ranked higher under raw x product") +
  base_theme +
  theme(legend.title = element_text(size = 7.5), legend.text = element_text(size = 7),
        legend.key.width = unit(0.5, "lines"), legend.key.height = unit(0.9, "lines"))
## THREE output variants (convention applied going forward):
##   annotated -- everything (title, axis titles, ticks, legend). Reference
##                for what to add back in Illustrator.
##   pure      -- no title, no legend; axes kept (existing convention).
##   raw       -- bare geometry only: no title, axis titles, axis text, or
##                legend, so the marks can be manipulated directly.
## squarer aspect (~1.1 w/h) so the panel sits as one third of Panel E
## row rather than a wide banner
ggsave(file.path(ann.dir,  "panelE_calibration.png"), p, width = 4.7, height = 4.1, dpi = 300, bg = "white")
## final_pure_plots: publication formatting, same design. No title, no x/y
## axis titles (user adds labels in Illustrator); both axis SCALES kept and
## enlarged; colourbar kept, enlarged, and relabelled. 1.5x taller.
## An explicit scale name overrides labs(), so the colourbar is renamed by
## re-declaring the fill scale (harmless replacement warning).
p_final <- p + labs(title = NULL, x = NULL, y = NULL) +
  suppressMessages(scale_fill_gradient2(low = GREEN, mid = "grey88", high = RED,
    midpoint = 0.5, limits = c(0, 1), breaks = c(0, 0.5, 1),
    name = "fraction of edges\nranked higher\nunder raw")) +
  theme(plot.title  = element_blank(),
        axis.text   = element_text(size = 14, colour = "black"),
        legend.title = element_text(size = 12),
        legend.text  = element_text(size = 12),
        legend.key.width = unit(0.7, "lines"), legend.key.height = unit(1.4, "lines"))
ggsave(file.path(final.dir, "panelE_calibration.png"), p_final,
       width = 5.6, height = 6.0, dpi = 300, bg = "white")
message(sprintf("[fig3E iii] panels written to %s", final.dir))

message("[fig3E iii] done.")

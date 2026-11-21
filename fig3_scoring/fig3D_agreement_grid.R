## fig3_scoring/fig3D_agreement_grid.R
## Fig. 3D: do the scoring settings agree, and does the answer depend on whether
## you compare LRMs or edges? Three plots in one row, all as percentiles with a
## dashed 1:1 line:
##   left   one point per LRM (558), total score, raw x product vs norm x product
##   middle the same comparison per edge (each edge's percentile within its LRM)
##   right  per edge, norm x product vs norm x minimum
## Percentiles put both resolutions on the same 0-100 axes. Edge plots use the
## fixed 150,000-edge sample from 01_extract_scores.R; density is binned, not
## further subsampled. The two edge plots share one uncapped color range.
## Vertical striping in the raw x product axis is real: Xenium counts are small
## integers, so raw products tie often.
## Input : fig3_scoring/data/lrm_total_wide.csv, score_<setting>.parquet
## Output: fig3_scoring/panels/panelD_agreement_grid.png (and panels_annotated/)
##         fig3_scoring/tables/panelD_agreement_stats.csv
## Time  : about 3 minutes

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2)
                  library(patchwork); library(hexbin)})
setDTthreads(6)

data.dir  <- block_dir("fig3_scoring", "data")              # from 01_extract_scores.R
inter.dir <- block_dir("fig3_scoring", "tables")            # result tables
ann.dir   <- block_dir("fig3_scoring", "panels_annotated")  # same panels with titles and axis titles
final.dir <- block_dir("fig3_scoring", "panels")            # panels as placed in the figure

SETTINGS <- c("raw_product", "norm_product", "norm_minimum")
COMPARISONS <- list(
  list(key = "count",  x = "raw_product",  y = "norm_product",
       xlab = "raw x product",  ylab = "norm x product",
       title = "Count axis (method held constant)"),
  list(key = "method", x = "norm_product", y = "norm_minimum",
       xlab = "norm x product", ylab = "norm x minimum",
       title = "Method axis (count held constant)")
)

HEXBINS <- 120L                      # fine bins sharpen the lens boundary
LIM     <- c(-4, 104)                # padded: hexagon polygons at 0/100 would clip
POINT_COL <- "#0d3b73"
TURBO <- c("#30123b","#4145ab","#4675ed","#39a2fc","#1bcfd4","#24eca6","#61fc6c",
           "#a4fc3b","#d1e834","#f3c63a","#fe9b2d","#f36315","#d93806","#b11901","#7a0403")

pct <- function(v) 100 * (frank(v, ties.method = "average") - 0.5) / length(v)

## ---- load and convert to percentile ---------------------------------------
wide <- fread(file.path(data.dir, "lrm_total_wide.csv"))
for (s in SETTINGS) wide[, (paste0("p_", s)) := pct(get(s))]

ed <- NULL
for (s in SETTINGS) {
  ## unique(): two Cxcl1 interactions carry exact-duplicate rows (CLAUDE.md
  ## gotcha). Left in, a merge turns each into 4 rows and both pass the
  ## 200-edge bar (506 interactions qualify, not 508).
  x <- unique(as.data.table(read_parquet(file.path(data.dir, paste0("score_", s, ".parquet")))))
  x <- x[, c("edge", "LRM", s), with = FALSE]
  ed <- if (is.null(ed)) x else merge(ed, x, by = c("edge", "LRM"))
}
for (s in SETTINGS) ed[, (paste0("p_", s)) := pct(get(s)), by = LRM]
message(sprintf("[fig3D] %s edge x LRM rows across %d LRMs",
                format(nrow(ed), big.mark = ","), uniqueN(ed$LRM)))

## ---- shared, uncapped fill range across both edge panels -------------------
hex_max <- max(vapply(COMPARISONS, function(cp)
  max(hexbin(ed[[paste0("p_", cp$x)]], ed[[paste0("p_", cp$y)]],
             xbins = HEXBINS, xbnds = LIM, ybnds = LIM)@count), numeric(1)))
message(sprintf("[fig3D] shared hexbin fill range: 1 - %d edges (uncapped)", hex_max))

## ---- shared plot furniture -------------------------------------------------
base_theme <- theme_minimal(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid        = element_blank(),
        axis.line         = element_line(colour = "black", linewidth = 0.35),
        axis.ticks        = element_line(colour = "black", linewidth = 0.35),
        plot.background   = element_rect(fill = "white", colour = NA),
        panel.background  = element_rect(fill = "white", colour = NA),
        plot.title        = element_text(size = 9, face = "plain"))

## 1:1 line in black: it must stay legible BOTH against the white background
## of the aggregate panels and against turbo's orange/yellow core in the edge
## panels. A bright hue (magenta, red) sits close to turbo's warm end and
## competes with the data; black is the only high-contrast choice on both.
one_to_one <- geom_abline(slope = 1, intercept = 0, colour = "black",
                          linewidth = 0.5, linetype = "dashed")
axes <- list(
  scale_x_continuous(limits = LIM, breaks = c(0, 50, 100), expand = c(0, 0)),
  scale_y_continuous(limits = LIM, breaks = c(0, 50, 100), expand = c(0, 0)))
hex_fill <- scale_fill_gradientn(colours = TURBO, trans = "log10",
                                 limits = c(1, hex_max), name = "edges")

## ---- panel builder ---------------------------------------------------------
## MUST stay a function. Building these inline in the loop as
## `aes(get(px), get(py))` is silently wrong: aes() stores the unevaluated
## expression, which resolves at ggsave() time -- after the loop -- so every
## panel draws the LAST comparison while labs(), evaluated eagerly, still
## prints the correct per-panel labels. That produced a 2x2 in which all four
## panels showed the same data under four correct-looking titles. A function
## call gives each aes() its own environment. See the run-time guard below.
build_panels <- function(px, py, xlab, ylab) {
  lab_x <- sprintf("%s (percentile)", xlab)
  lab_y <- sprintf("%s (percentile)", ylab)
  list(
    agg = ggplot(wide, aes(.data[[px]], .data[[py]])) +
      one_to_one +
      geom_point(size = 0.9, alpha = 0.55, colour = POINT_COL, stroke = 0) +
      axes + coord_fixed() + base_theme +
      labs(title = sprintf("per interaction (n = %d)", nrow(wide)), x = lab_x, y = lab_y),
    edge = ggplot(ed, aes(.data[[px]], .data[[py]])) +
      geom_hex(bins = HEXBINS) + hex_fill +
      one_to_one +
      axes + coord_fixed() + base_theme +
      labs(title = sprintf("per edge (n = %s)", format(nrow(ed), big.mark = ",")),
           x = lab_x, y = lab_y)
  )
}

## ---- build panels and statistics -------------------------------------------
panels <- list(); stats <- list()
for (cp in COMPARISONS) {
  px <- paste0("p_", cp$x); py <- paste0("p_", cp$y)
  panels[[cp$key]] <- build_panels(px, py, cp$xlab, cp$ylab)

  shift_edge <- abs(ed[[px]]   - ed[[py]])
  shift_agg  <- abs(wide[[px]] - wide[[py]])
  per_lrm    <- ed[, .(r = if (.N >= 200) cor(get(cp$x), get(cp$y), method = "spearman")
                            else NA_real_), by = LRM]$r
  stats[[cp$key]] <- data.table(
    comparison            = cp$title,
    aggregate_spearman    = round(cor(wide[[cp$x]], wide[[cp$y]], method = "spearman"), 3),
    edge_median_spearman  = round(median(per_lrm, na.rm = TRUE), 3),
    agg_median_shift      = round(median(shift_agg), 1),
    agg_q90_shift         = round(quantile(shift_agg, 0.90), 1),
    edge_median_shift     = round(median(shift_edge), 1),
    edge_q90_shift        = round(quantile(shift_edge, 0.90), 1))
}
st <- rbindlist(stats)
fwrite(st, file.path(inter.dir, "panelD_agreement_stats.csv"))

## ---- guard against the lazy-evaluation failure described above -------------
b1 <- ggplot_build(panels$count$edge)$data[[1]]
b2 <- ggplot_build(panels$method$edge)$data[[1]]
if (nrow(b1) == nrow(b2) && isTRUE(all.equal(b1$x, b2$x)) && isTRUE(all.equal(b1$y, b2$y)))
  stop("[fig3D] FATAL: the two edge panels render identical data.")
message(sprintf("[fig3D] guard OK: edge panels differ (%d vs %d hexagons)", nrow(b1), nrow(b2)))

## ---- assemble as a single 3-across row -------------------------------------
## Restructured from the original 2x2. The two aggregate panels were near-
## identical tight diagonals carrying one message ("aggregate agrees"), so
## only ONE is kept, paired with the two edge hexbins. Panels 1-2 are the
## SAME comparison (count axis) at two resolutions -- the core "resolution
## matters" contrast -- and panel 3 adds the method-axis edge view, which
## disagrees far less. This is both more compact (one row, fits a journal
## figure) and less redundant.
retitle <- function(p, ti) p + labs(title = ti)
nolegend <- function(p) p + theme(legend.position = "none")

p_agg  <- retitle(nolegend(panels$count$agg),  "per interaction (aggregate)")
p_ecnt <- retitle(panels$count$edge,           "per edge (count axis)")
p_emth <- retitle(panels$method$edge,          "per edge (method axis)")

## annotated: titles + one shared hexbin colourbar on the right
row_ann <- (p_agg | p_ecnt | p_emth) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

## pure: no titles, no legend, axes kept
row_pure <- (retitle(nolegend(panels$count$agg),  NULL) |
             retitle(nolegend(panels$count$edge),  NULL) |
             retitle(nolegend(panels$method$edge), NULL))

## raw: bare geometry only (theme_void), for Illustrator
voidify <- function(p) p + theme_void() + theme(legend.position = "none", plot.title = element_blank())
row_raw <- (voidify(panels$count$agg) | voidify(panels$count$edge) | voidify(panels$method$edge))

ggsave(file.path(ann.dir,  "panelD_agreement_grid.png"), row_ann,
       width = 10.5, height = 3.4, dpi = 300, bg = "white")
## ---- final_pure_plots: publication formatting ------------------------------
## Same design, formatting only: no axis titles, no plot titles, the axis
## SCALE (tick numbers) kept but much larger, and one shared "# of (edge, LRM) pairs"
## colourbar with large text. For placement in the manuscript figure.
## fonts at ~80% of the first pass; wider plot.margin so the panels sit
## further apart (room for axis labels the user adds later in Illustrator).
pub <- theme(axis.title  = element_blank(),
             plot.title  = element_blank(),
             axis.text   = element_text(size = 15, colour = "black"),
             axis.ticks  = element_line(colour = "black", linewidth = 0.5),
             plot.margin = margin(6, 28, 6, 28))
## an explicit scale `name` overrides labs(fill=), so rename by re-declaring
## the fill scale rather than via labs(); the replacement warning is harmless.
pubify <- function(p, keep_leg) {
  p <- p + labs(title = NULL, x = NULL, y = NULL) + pub
  if (keep_leg)
    suppressMessages(p + scale_fill_gradientn(colours = TURBO, trans = "log10",
                        limits = c(1, hex_max), name = "# of (edge, LRM) pairs"))
  else p + theme(legend.position = "none")
}
row_final <- (pubify(panels$count$agg, FALSE) | pubify(panels$count$edge, TRUE) |
              pubify(panels$method$edge, TRUE)) +
  plot_layout(guides = "collect") &
  theme(legend.position   = "right",
        legend.title      = element_text(size = 14),
        legend.text       = element_text(size = 13),
        legend.key.height = unit(2.0, "lines"),
        legend.key.width  = unit(0.9, "lines"))
ggsave(file.path(final.dir, "panelD_agreement_grid.png"), row_final,
       width = 14, height = 4.2, dpi = 300, bg = "white")
message(sprintf("[fig3D] panels written to %s", final.dir))

message("\n[fig3D] ===== summary =====")
print(st)
message("[fig3D] Read by ROW: same settings and data, only the resolution changes.")
message("[fig3D] Read by COLUMN: how hard each axis of the 2x2 perturbs the scoring.")
message("[fig3D] done.")

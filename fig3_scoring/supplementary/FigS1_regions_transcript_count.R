## fig3_scoring/supplementary/FigS1_regions_transcript_count.R
## Additional file 1: Fig. S1. The regions that raw and normalized scoring
## emphasize in section PNX7_F1_Ad differ in transcripts per cell (supports the
## Fig. 3C paragraph of Results).
##   A  cell types, transitional macrophages and ATII highlighted: the hand-made
##      TissuePlex render in supplementary/inputs/, reused as is
##   B  the same section colored by transcripts per cell
##   C  transcripts per cell for each cell type in the section, ranked by median;
##      doublet and low-count classes excluded
## The three regions are k-means clusters of the cell coordinates (k = 3,
## set.seed(1), nstart = 10, cells sorted by name); their sizes and mean counts
## are checked against the values reported.
## Input : shared/cell_meta.parquet; supplementary/inputs/FigS1A_celltype_map_TissuePlex.png
## Output: fig3_scoring/supplementary/FigS1/FigS1A_..., FigS1B_..., FigS1C_..., FigS1_...png
## Time  : under a minute
## The published Fig. S1 was assembled in Illustrator from panels A-C.

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2)
                  library(patchwork); library(png); library(grid)})

out.dir <- block_dir("fig3_scoring", "supplementary", "FigS1")
render  <- "fig3_scoring/supplementary/inputs/FigS1A_celltype_map_TissuePlex.png"

SECTION <- "PNX7_F1_Ad"
PIXEL   <- 0.2125                       # um per image pixel (experiment.xenium)
TM_COL  <- "#1FFFFF"; ATII_COL <- "#4682B4"; OTHER <- "#BBBBBB"   # Type.6 palette

project_theme <- theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        strip.background = element_blank())

cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
                                 col_select = c("cell", "x", "y", "TMA", "Type.6", "nCount_Xenium")))[TMA == SECTION]
setnames(cm, "nCount_Xenium", "nCount")
## k-means depends on row order: cells sorted by name.
setorder(cm, cell)
set.seed(1)
km <- kmeans(cm[, .(x, y)], centers = 3, nstart = 10)
cm[, region_id := km$cluster]
reg <- cm[, .(n = .N, mean_nCount = round(mean(nCount)),
              top = names(sort(table(Type.6), decreasing = TRUE))[1],
              cx = mean(x), cy = mean(y)), by = region_id]
print(reg)
## The region sizes and mean counts reported in the manuscript.
stopifnot(setequal(reg$n, c(6979L, 6894L, 9151L)), setequal(reg$mean_nCount, c(196, 97, 123)))
reg[, label := fifelse(mean_nCount == max(mean_nCount),
                       sprintf("emphasized under raw scoring\nmean %d transcripts/cell", mean_nCount),
                fifelse(mean_nCount == min(mean_nCount),
                       sprintf("emphasized under normalized scoring\nmean %d transcripts/cell", mean_nCount),
                       sprintf("largest region\nmean %d transcripts/cell", mean_nCount)))]

## ---- a: the TissuePlex cell-type render ------------------------------------
## Drawn as a ggplot raster (not wrap_elements) so the title sits above the
## image instead of on top of it.
img <- readPNG(render)
## The render has no key of its own, so one is drawn from off-canvas dummy
## points in the render's exact colors (gray = #6E6E6E, the highlight palette).
key <- data.table(x = -1e6, y = -1e6,
                  type = factor(c("Transitional macrophage", "ATII", "other cell types"),
                                levels = c("Transitional macrophage", "ATII", "other cell types")))
pa <- ggplot() +
  annotation_raster(img, xmin = 0, xmax = ncol(img), ymin = 0, ymax = nrow(img), interpolate = TRUE) +
  geom_point(data = key, aes(x, y, colour = type), shape = 15, size = 5) +
  scale_colour_manual(values = c("Transitional macrophage" = TM_COL, "ATII" = ATII_COL,
                                 "other cell types" = "#6E6E6E"), name = "cell type") +
  scale_x_continuous(limits = c(0, ncol(img)), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, nrow(img)), expand = c(0, 0)) +
  coord_equal() +
  labs(title = "Cell types") +
  theme_void(base_family = "Helvetica") +
  theme(plot.title = element_text(size = 12, hjust = 0.5), legend.position = "bottom")

## ---- b: transcripts per cell, same orientation as the render ---------------
## Image coordinates: x to the right, y downward (pixels = um / PIXEL).
## Color limits span the central 5-95% of cells, squished: on the full 1-1000
## range the two-fold difference between region means (97 vs 196) is invisible.
lims <- quantile(cm$nCount[cm$nCount > 0], c(0.05, 0.95))
pb <- ggplot(cm[order(nCount)], aes(x / PIXEL, y / PIXEL, colour = pmax(nCount, 1))) +
  geom_point(size = 0.35, stroke = 0) +
  scale_colour_viridis_c(option = "plasma", trans = "log10", limits = lims,
                         oob = scales::squish, name = "transcripts\nper cell") +
  ## No region labels on the map (user, 2026-10-20): the color bar carries the
  ## information; region means go in the legend text.
  scale_y_reverse() + coord_equal() +
  labs(title = "Transcripts per cell") +
  theme_void(base_family = "Helvetica") +
  theme(plot.background = element_rect(fill = "black", colour = NA),
        panel.background = element_rect(fill = "black", colour = NA),
        plot.title = element_text(colour = "white", size = 12, hjust = 0.5),
        legend.text = element_text(colour = "white"), legend.title = element_text(colour = "white"))

## ---- c: transcripts per cell by cell type -----------------------------------
ct <- cm[!grepl("Doublet|LowCount|Low-Count", Type.6)]
ord <- ct[, .(m = median(nCount)), by = Type.6][order(m), Type.6]
ct[, Type.6 := factor(Type.6, levels = ord)]
ct[, hl := fifelse(Type.6 == "Transitional-Macrophage", "tm", fifelse(Type.6 == "ATII", "atii", "other"))]
pc <- ggplot(ct, aes(Type.6, nCount, fill = hl)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, colour = "black", width = 0.7) +
  scale_fill_manual(values = c(tm = TM_COL, atii = ATII_COL, other = OTHER), guide = "none") +
  scale_y_log10() +
  coord_cartesian(ylim = quantile(ct$nCount[ct$nCount > 0], c(0.01, 0.995))) +
  labs(x = NULL, y = "transcripts per cell", title = sprintf("Transcripts per cell by cell type (%s)", SECTION)) +
  project_theme +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
        plot.title = element_text(size = 12, hjust = 0.5))

ggsave(file.path(out.dir, "FigS1B_transcript_count_map.png"), pb, width = 6, height = 6.3, dpi = 300, bg = "black")
ggsave(file.path(out.dir, "FigS1C_transcripts_by_celltype.png"), pc, width = 12, height = 4.6, dpi = 300, bg = "white")
file.copy(render, file.path(out.dir, "FigS1A_celltype_map_TissuePlex.png"), overwrite = TRUE)

fig <- (pa | pb) / pc + plot_layout(heights = c(1.25, 0.9)) +
  plot_annotation(tag_levels = "A") &
  ## mid-gray: panel b's background is black, so a black tag would vanish
  theme(plot.tag = element_text(family = "Helvetica", face = "bold", size = 14, colour = "grey50"))
ggsave(file.path(out.dir, "FigS1_regions_transcript_count.png"), fig, width = 13, height = 12.5, dpi = 300, bg = "white")
message("wrote ", out.dir)

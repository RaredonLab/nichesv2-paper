## fig3_scoring/fig3B_scoring_schematic.R
## Fig. 3B: the scoring schematic. Two sender -> receiver pairs with the same
## composition (ligand 0.5 and receptor 0.6 of each cell's transcripts) but
## different transcript counts:
##   high-count pair: ligand 3 of 6 transcripts, receptor 9 of 15
##   low-count pair : ligand 1 of 2 transcripts, receptor 3 of 5
## Raw scores separate the pairs (product 27 vs 3, minimum 3 vs 1); normalized
## scores do not (product 0.3, minimum 0.5 for both). Normalization is drawn as
## a simple proportion; the paper's log-normalization depends only on that
## proportion, so the pairs stay equal.
## This script draws the cells and the color key. The score table in the panel
## was built by hand in Illustrator.
## Input : none
## Output: fig3_scoring/panels/panelB_schematic_cells.svg, panelB_schematic_key.svg
## Time  : seconds

source("config/paths.R")
suppressMessages({library(ggplot2); library(data.table)})
OUT <- block_dir("fig3_scoring", "panels")
OI  <- c(raw = "#D55E00", norm = "#009E73",                 # figure-wide roles
         lig = "#CC79A7", rec = "#0072B2", other = "#BBBBBB") # transcripts
mm  <- function(x) x / 25.4
FONT <- "Helvetica"

save_svg <- function(p, name, w, h) {          # SVG keeps text editable in Illustrator
  svglite::svglite(file.path(OUT, paste0(name, ".svg")), width = mm(w), height = mm(h))
  print(p); invisible(dev.off())
}

## ---- 1. cells + transcripts, no text --------------------------------------
circ <- function(x0, y0, r, n = 200)
  data.table(x = x0 + r * cos(seq(0, 2 * pi, len = n)), y = y0 + r * sin(seq(0, 2 * pi, len = n)))
dots <- function(x0, y0, r, kinds, seed) {         # non-overlapping positions inside the cell
  set.seed(seed); out <- NULL
  while (is.null(out) || nrow(out) < length(kinds)) {
    p <- data.table(x = runif(1, -1, 1), y = runif(1, -1, 1))
    if (p$x^2 + p$y^2 < 0.62 &&
        (is.null(out) || all(sqrt((out$x - p$x)^2 + (out$y - p$y)^2) > 0.34))) out <- rbind(out, p)
  }
  out[, `:=`(x = x0 + r * x, y = y0 + r * y, kind = kinds)]
}
Y1 <- 3.0; Y2 <- 0.75
cells <- list(list(x = 1.0, y = Y1, r = 0.85, k = c(rep("lig", 3), rep("other", 3)), s = 1),
              list(x = 4.2, y = Y1, r = 1.35, k = c(rep("rec", 9), rep("other", 6)), s = 2),
              list(x = 1.0, y = Y2, r = 0.48, k = c("lig", "other"), s = 3),
              list(x = 4.2, y = Y2, r = 0.76, k = c(rep("rec", 3), rep("other", 2)), s = 4))
outl <- rbindlist(lapply(seq_along(cells), function(i) circ(cells[[i]]$x, cells[[i]]$y, cells[[i]]$r)[, id := i]))
dt   <- rbindlist(lapply(cells, function(c) dots(c$x, c$y, c$r, c$k, c$s)))
pc <- ggplot() +
  geom_path(data = outl, aes(x, y, group = id), linewidth = 0.5) +
  geom_point(data = dt, aes(x, y, colour = kind), size = 2.2, show.legend = FALSE) +
  annotate("segment", x = 1.95, xend = 2.75, y = Y1, yend = Y1, arrow = arrow(length = unit(2, "mm")), linewidth = 0.5) +
  annotate("segment", x = 1.55, xend = 3.35, y = Y2, yend = Y2, arrow = arrow(length = unit(2, "mm")), linewidth = 0.5) +
  scale_colour_manual(values = c(lig = OI[["lig"]], rec = OI[["rec"]], other = OI[["other"]])) +
  coord_equal(xlim = c(0.05, 5.65), ylim = c(-0.1, 4.45), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))
save_svg(pc, "panelB_schematic_cells", w = 80, h = 65)

FS <- 2.3                                            # ~6.5 pt

## ---- 2. transcript colour key --------------------------------------------
## two lines: "ligand  receptor" / "other transcript" (fits under the cells; NW 2026-09-28)
key <- data.table(x = c(0, 1.55, 0), y = c(0, 0, -0.6),
                  t = c("ligand", "receptor", "other transcript"), k = c("lig", "rec", "other"))
pk <- ggplot(key) +
  geom_point(aes(x, y, colour = k), size = 2.2, show.legend = FALSE) +
  geom_text(aes(x + 0.18, y, label = t), hjust = 0, size = FS, family = FONT) +
  scale_colour_manual(values = c(lig = OI[["lig"]], rec = OI[["rec"]], other = OI[["other"]])) +
  coord_cartesian(xlim = c(-0.2, 2.9), ylim = c(-0.9, 0.3), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))
save_svg(pk, "panelB_schematic_key", w = 34, h = 13)

message("DONE 02_panelB_scoring_schematic")

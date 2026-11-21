## fig6_niche/fig6CD_keys.R
## Keys for Fig. 6C and 6D, drawn white on black to sit next to the images.
##   fig6C_celltype_key, fig6C_transcript_key  for the two TissuePlex close-ups
##        (Tnc-Itgb6, Day 0 and Day 7). Colors were sampled from the exported
##        renders, because TissuePlex draws cells semi-transparent on black.
##        Tnc = pink, Itgb6 = red.
##   fig6C_edge_colourbar  viridis, 0 to 6, the fixed edge-score scale of both close-ups
##   fig6D_celltype_key    for the whole-section maps (full-opacity palette colors)
## The close-ups themselves are TissuePlex renders made by hand (tissueplex_views.md).
## Input : none
## Output: fig6_niche/panels/fig6C_{celltype,transcript}_key.{png,pdf},
##         fig6C_edge_colourbar.{png,pdf}, fig6D_celltype_key.{png,pdf}
## Time  : seconds

source("config/paths.R")
suppressMessages(library(ggplot2))
FINAL_DIR <- block_dir("fig6_niche", "panels")
PT <- 6                                # printed font size
fs <- PT / .pt

## ---- 1. two separate keys (NW 2026-10-26): cell types | transcripts ----------
## Same font, swatch size and row spacing in both, so they line up when placed
## side by side. Black background; each file is cropped to its own content.
cells <- data.frame(lab = c("Transitional-Epithelium", "Transitional-Fibroblasts",
                            "Transitional-Macrophage", "other cells"),
                    col = c("#00B45A", "#7C16B0", "#16B4B4", "#4E4E4E"))
tx    <- data.frame(lab = c("Tnc", "Itgb6"), col = c("#E1BDED", "#EB461A"))
DY <- 2.45; KEY <- 1.6; PAD <- 1.0

key_plot <- function(d, shape, W, italic = FALSE) {
  H <- 2 * PAD + KEY + DY * (nrow(d) - 1)
  d$y <- H - PAD - KEY/2 - DY * (seq_len(nrow(d)) - 1)
  p <- ggplot(d)
  p <- if (shape == "square")
    p + geom_rect(aes(xmin = PAD, xmax = PAD + KEY, ymin = y - KEY/2, ymax = y + KEY/2, fill = col), colour = NA)
  else p + geom_point(aes(x = PAD + KEY/2, y = y, colour = col), size = 1.9)
  p <- p + geom_text(aes(x = PAD + KEY + 1, y = y, label = lab), hjust = 0, vjust = 0.5, size = fs,
                     colour = "white", family = "Helvetica", fontface = if (italic) "italic" else "plain") +
    scale_fill_identity() + scale_colour_identity() +
    coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE) +
    theme_void() + theme(plot.background = element_rect(fill = "black", colour = NA),
                         panel.background = element_rect(fill = "black", colour = NA),
                         plot.margin = margin(0, 0, 0, 0))
  list(p = p, H = H)
}
for (k in list(list(n = "fig6C_celltype_key",   d = cells, s = "square", W = 30,  it = FALSE),
               list(n = "fig6C_transcript_key", d = tx,    s = "circle", W = 9.5, it = TRUE))) {
  kp <- key_plot(k$d, k$s, k$W, k$it)
  for (ext in c("png", "pdf"))
    ggsave(file.path(FINAL_DIR, paste0(k$n, ".", ext)), kp$p, width = k$W, height = kp$H,
           units = "mm", dpi = 600, bg = "black")
}

## ---- 2. thin vertical edge-score colour bar ----------------------------------
## bar 2 mm x 50 mm; tick numbers 0 and 6 on the right, no title
BW <- 2; BH <- 50; CW <- 6; CH <- BH + 4; X0 <- 1; Y0 <- 2
## one raster (not stacked rects, which left hairline seams); top row = 6
grad <- matrix(rev(viridisLite::viridis(256)), ncol = 1)
cb <- ggplot() +
  annotation_raster(grad, xmin = X0, xmax = X0 + BW, ymin = Y0, ymax = Y0 + BH, interpolate = TRUE) +
  annotate("text", x = X0 + BW + 0.6, y = c(Y0, Y0 + BH), label = c("0", "6"),
           hjust = 0, vjust = 0.5, size = fs, colour = "white", family = "Helvetica") +
  coord_fixed(xlim = c(0, CW), ylim = c(0, CH), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "black", colour = NA),
                       plot.margin = margin(0, 0, 0, 0))
for (ext in c("png", "pdf"))
  ggsave(file.path(FINAL_DIR, paste0("fig6C_edge_colourbar.", ext)), cb, width = CW, height = CH,
         units = "mm", dpi = 600, bg = "black")
message("DONE fig6C keys")

## ---- 3. Fig. 6D key (whole-section maps), loose vertical layout ---------------
## For the black space right of the four maps (~22 mm wide). Colours are the
## FULL-opacity palette used by fig6ABD_composition.R (cell.type.colors + grey35), not the
## darker semi-transparent TissuePlex colours of 6C. Long names wrap at the hyphen.
dk <- data.frame(lab = c("Transitional-\nEpithelium", "Transitional-\nFibroblasts",
                         "Transitional-\nMacrophage", "other cells"),
                 col = c("#00FF7F", "#B01FFA", "#1FFFFF", "#595959"))
DW <- 22; DH <- 30; DKEY <- 2.2
dk$y <- DH - 4 - 7 * (seq_len(nrow(dk)) - 1)
pd <- ggplot(dk) +
  geom_rect(aes(xmin = 1, xmax = 1 + DKEY, ymin = y - DKEY/2, ymax = y + DKEY/2, fill = col), colour = NA) +
  geom_text(aes(x = 1 + DKEY + 1.2, y = y, label = lab), hjust = 0, vjust = 0.5, lineheight = 0.9,
            size = fs, colour = "white", family = "Helvetica") +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, DW), ylim = c(0, DH), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "black", colour = NA),
                       plot.margin = margin(0, 0, 0, 0))
for (ext in c("png", "pdf"))
  ggsave(file.path(FINAL_DIR, paste0("fig6D_celltype_key.", ext)), pd, width = DW, height = DH,
         units = "mm", dpi = 600, bg = "black")
message("DONE fig6D key")

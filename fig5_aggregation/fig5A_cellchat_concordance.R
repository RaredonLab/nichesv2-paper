## fig5_aggregation/fig5A_cellchat_concordance.R
## Fig. 5A: agreement of NICHESv2 with spatial CellChat. Three square plots (3000 px,
## 600 dpi) that print at the same height:
##   fig5A_histogram        per-LRM Spearman correlation, by sender and by receiver;
##                          dashed lines = medians
##   fig5A_circle_NICHESv2  Hgf-Met, NICHESv2 summed edge score per cell-type pair
##   fig5A_circle_CellChat  Hgf-Met, CellChat probability per cell-type pair
## Circles: the top 8 cell-type pairs of each tool (their union of cell types), each
## tool scaled to its own maximum; CellChat's labels hidden and horizontal labels
## drawn outside each node; both cropped to one common box by _crop_square.py.
## Input : fig5_aggregation/data/cellchat_perLRM_rho.parquet, cellchat_spatial_communication.parquet;
##         shared/edges_raw_product.parquet
## Output: fig5_aggregation/panels/fig5A_{histogram,circle_NICHESv2,circle_CellChat}.png
## Time  : about 10 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2); library(CellChat)})
source("fig5_aggregation/_style.R")
source("shared/palette_celltype.R")
D <- block_dir("fig5_aggregation", "data")
EDGES <- edges_parquet("raw_product")
dir.create(FINAL_DIR, showWarnings = FALSE, recursive = TRUE)

SIDE <- 5.0      # inches, square: identical for all three plots
DPI  <- 600
## Circle plots: full cell-type names kept, WRAPPED to two lines and drawn
## HORIZONTALLY (no rotation) just outside each node. Halving the label width
## and cutting the network to the top-8 channels per tool (11 nodes) buys enough
## room for ~7 pt labels in print while the network still fills ~56% of the radius.
TOPK      <- 8L    # top channels per tool -> 11 nodes (10-12 target)
CEX       <- 1.00  # 12 pt on the 9 in canvas -> ~4 pt once placed at 50 mm
MARGIN    <- 1.00  # expands coordinate limits -> network smaller, labels get room
GAP       <- 0.18  # radial offset node centre -> label (node radius 0.065)
CANVAS    <- 9.0   # oversized render; auto-cropped to the ink, then squared
VSIZE_MAX <- 8     # netVisual_circle node size -> radius (VSIZE_MAX+5)/200 in user units
NODE_R    <- (VSIZE_MAX + 5)/200
rolecol <- c(sender = COL_OUT, receiver = COL_IN)
rolelab <- c(sender = "by sender", receiver = "by receiver")

## ---- A1: per-pathway agreement histogram (square) --------------------------
rho  <- as.data.table(read_parquet(file.path(D, "cellchat_perLRM_rho.parquet")))[basis=="cmean_raw"]
meds <- rho[, .(m = median(rho)), by = role]

pA1 <- ggplot(rho, aes(rho, fill = role, colour = role)) +
  geom_histogram(binwidth = 0.05, position = "identity", boundary = 0,
                 alpha = 0.55, linewidth = 0.45) +          # solid outlines keep it bright
  geom_vline(data = meds, aes(xintercept = m, colour = role),
             linewidth = 0.8, linetype = "dashed", show.legend = FALSE) +
  ## The two curves are MARGINALS of the sender x receiver matrix (group by
  ## sending type and sum over all receivers, and vice versa), so "by sender" /
  ## "by receiver" is the accurate label; "sender-fixed" would wrongly imply
  ## conditioning on a single sender.
  scale_fill_manual(values = rolecol, labels = rolelab) +
  scale_colour_manual(values = rolecol, labels = rolelab) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  pure_theme(14) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1))
save_final(pA1, "fig5A_histogram", w = SIDE, h = SIDE, dpi = DPI)

## ---- A2/A3: the two circle plots, one file each (square) -------------------
excl <- function(v) grepl("Doublet|LowCount|Low.Count", v)

n2 <- open_dataset(EDGES) |>
  dplyr::filter(lrm == "Hgf|Met", !is.na(score)) |>
  dplyr::group_by(sending_type, receiving_type) |>
  dplyr::summarise(w = sum(score), .groups = "drop") |> dplyr::collect() |> as.data.table()
n2 <- n2[!excl(sending_type) & !excl(receiving_type)]

cc <- as.data.table(read_parquet(file.path(D, "cellchat_spatial_communication.parquet")))
cc <- cc[ligand == "Hgf" & receptor == "Met" & !excl(source) & !excl(target)]
ccm <- cc[, .(w = sum(prob)), by = .(source, target)]
setnames(ccm, c("source","target"), c("sending_type","receiving_type"))
for (dt in list(n2, ccm)) dt[, `:=`(sending_type = as.character(sending_type),
                                    receiving_type = as.character(receiving_type))]

top <- unique(c(n2[order(-w)][1:TOPK, paste(sending_type, receiving_type)],
                ccm[order(-w)][1:TOPK, paste(sending_type, receiving_type)]))
nodes <- sort(unique(c(sub(" .*","",top), sub(".* ","",top))))
mkmat <- function(dt) {
  M <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
  d2 <- dt[paste(sending_type, receiving_type) %in% top &
           sending_type %in% nodes & receiving_type %in% nodes]
  for (i in seq_len(nrow(d2))) M[d2$sending_type[i], d2$receiving_type[i]] <- d2$w[i]
  M / max(M)
}
M.n2 <- mkmat(n2); M.cc <- mkmat(ccm)

## Split a long cell-type name into two balanced lines at the hyphen nearest the
## middle ("Interstitial-Macrophages" -> "Interstitial-" / "Macrophages"), which
## halves the horizontal room a label needs while keeping the full name.
wrap2 <- function(s) {
  if (nchar(s) <= 12) return(s)
  pos <- gregexpr("-", s, fixed = TRUE)[[1]]
  if (pos[1] == -1) return(s)                       # e.g. Myofibroblasts
  p <- pos[which.min(abs(pos - nchar(s)/2))]
  paste0(substr(s, 1, p), "\n", substr(s, p + 1, nchar(s)))
}

## netVisual_circle centres each label ON its node, so long names sit on the
## circles and collide. We hide its labels (transparent colour) and place our
## own: horizontal, anchored just outside the node and aligned AWAY from the
## centre, so text never covers a circle. Nodes use the project cell-type
## palette; pale palette colours are given a thin dark outline so they stay
## visible on white. The canvas is oversized and auto-cropped to the ink, so
## the final margins are minimal.
circle_png <- function(M, file) {
  nm  <- rownames(M)
  g   <- igraph::graph_from_adjacency_matrix(M, mode = "directed", weighted = TRUE)
  ## reproduce netVisual_circle -> plot.igraph's layout transform (scale, then
  ## norm_coords to [-1,1]) so we know exactly where each node is drawn
  co  <- scale(igraph::layout_(g, igraph::in_circle()))
  nrm <- function(v) 2*(v - min(v))/(max(v) - min(v)) - 1
  nx  <- nrm(co[,1]); ny <- nrm(co[,2])

  png(file.path(FINAL_DIR, file), width = CANVAS*DPI, height = CANVAS*DPI, res = DPI)
  par(xpd = TRUE, mar = rep(0.2, 4))
  netVisual_circle(M, weight.scale = TRUE, edge.weight.max = 1, title.name = NULL,
                   color.use = cell.type.colors[nm], vertex.size.max = VSIZE_MAX,
                   vertex.label.cex = CEX, vertex.label.color = "#00000000",  # hidden
                   arrow.size = 0.5, margin = MARGIN)
  ## outline every node (frame.color is set to the fill by netVisual_circle, so
  ## lightgoldenrod / #FFF000 / #cbc2fa would otherwise disappear on white)
  symbols(nx, ny, circles = rep(NODE_R, length(nm)), inches = FALSE, add = TRUE,
          fg = "grey25", lwd = 1.2)
  for (i in seq_along(nm)) {
    dx <- nx[i]; dy <- ny[i]; r <- sqrt(dx^2 + dy^2)
    ux <- dx/r; uy <- dy/r                                   # outward unit vector
    if (abs(ux) > 0.30) {                                    # left / right of ring
      adj <- c(if (ux > 0) 0 else 1, 0.5)
    } else {                                                 # top / bottom of ring
      adj <- c(0.5, if (uy > 0) 0 else 1)
    }
    text(dx + GAP*ux, dy + GAP*uy, labels = wrap2(nm[i]), adj = adj,
         cex = CEX, col = INK, family = "Helvetica")
  }
  dev.off(); message("  final -> ", file)
}
circle_png(M.n2, "fig5A_circle_NICHESv2.png")
circle_png(M.cc, "fig5A_circle_CellChat.png")

## Crop each circle PNG to its ink bounding box (minimal margin), pad back to a
## SQUARE (so all three Fig. 5A plots keep one aspect and equal height), and
## resize to the common 3000 px. Both circles are cropped to a COMMON box so the
## two networks stay exactly the same scale as each other.
system2("python3", c("fig5_aggregation/_crop_square.py", FINAL_DIR))
cat("nodes:", length(nodes), "| channels:", length(top), "\n")
message("done")

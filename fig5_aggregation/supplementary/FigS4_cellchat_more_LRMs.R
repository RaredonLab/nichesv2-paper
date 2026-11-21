## fig5_aggregation/supplementary/FigS4_cellchat_more_LRMs.R
## Additional file 1: Fig. S4. NICHESv2 and CellChat circle plots for five more LRMs,
## from high to low agreement, to show Hgf-Met in Fig. 5A was not chosen for its
## agreement (cited in the Fig. 5A paragraph of Results).
##   A-E  one LRM each, NICHESv2 (left) and CellChat (right), drawn as Fig. 5A
##   F    per-LRM Spearman correlation for these five and Hgf-Met, against the
##        atlas-wide medians of Fig. 5A (dashed)
## All ten circles are cropped to one shared box (FigS4_crop_common.py).
## Input : fig5_aggregation/data/cellchat_perLRM_rho.parquet, cellchat_spatial_communication.parquet;
##         shared/edges_raw_product.parquet
## Output: fig5_aggregation/supplementary/FigS4/FigS4_cellchat_more_LRMs.{png,pdf}
##         fig5_aggregation/supplementary/FigS4/parts/circle_<LRM>_<tool>.png
## Time  : about 30 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2)
                  library(CellChat); library(grid); library(png)})
source("fig5_aggregation/_style.R")
source("shared/palette_celltype.R")
D     <- block_dir("fig5_aggregation", "data")
EDGES <- edges_parquet("raw_product")
PARTS <- block_dir("fig5_aggregation", "supplementary", "FigS4", "parts")
OUTF  <- file.path(block_dir("fig5_aggregation", "supplementary", "FigS4"), "FigS4_cellchat_more_LRMs")

## Ordered from high to low agreement (sender rho)
SET <- c("Il18|Il18rap", "Dll4|Notch3", "Lpl|Lrp2", "Il1b|Il1r1", "Efnb2|Ephb1")
disp <- function(l) gsub("|", "-", l, fixed = TRUE)

## ---- circle settings: identical to fig5A_cellchat_concordance.R except CEX ----------
## Labels are larger than Fig. 5A (CEX 2.2 vs 1.0, on a larger canvas) because
## each circle prints at ~40 mm here instead of ~50 mm.
TOPK <- 8L; CEX <- 2.2; MARGIN <- 1.00; GAP <- 0.18; CANVAS <- 11.0; DPI <- 600
VSIZE_MAX <- 8; NODE_R <- (VSIZE_MAX + 5)/200

excl <- function(v) grepl("Doublet|LowCount|Low.Count", v)
n2all <- open_dataset(EDGES) |>
  dplyr::filter(lrm %in% SET, !is.na(score)) |>
  dplyr::group_by(lrm, sending_type, receiving_type) |>
  dplyr::summarise(w = sum(score), .groups = "drop") |> dplyr::collect() |> as.data.table()
cc <- as.data.table(read_parquet(file.path(D, "cellchat_spatial_communication.parquet")))
cc[, lrm := paste(ligand, receptor, sep = "|")]
ccall <- cc[lrm %in% SET, .(w = sum(prob)), by = .(lrm, source, target)]
setnames(ccall, c("source", "target"), c("sending_type", "receiving_type"))
for (dt in list(n2all, ccall)) dt[, `:=`(sending_type = as.character(sending_type),
                                         receiving_type = as.character(receiving_type))]

mats <- function(L) {
  n2 <- n2all[lrm == L & !excl(sending_type) & !excl(receiving_type)]
  cm <- ccall[lrm == L & !excl(sending_type) & !excl(receiving_type)]
  top <- unique(c(n2[order(-w)][seq_len(min(TOPK, .N)), paste(sending_type, receiving_type)],
                  cm[order(-w)][seq_len(min(TOPK, .N)), paste(sending_type, receiving_type)]))
  nodes <- sort(unique(c(sub(" .*", "", top), sub(".* ", "", top))))
  mk <- function(dt) {
    M <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
    d2 <- dt[paste(sending_type, receiving_type) %in% top &
             sending_type %in% nodes & receiving_type %in% nodes]
    for (i in seq_len(nrow(d2))) M[d2$sending_type[i], d2$receiving_type[i]] <- d2$w[i]
    M / max(M)
  }
  list(NICHESv2 = mk(n2), CellChat = mk(cm))
}

wrap2 <- function(s) {
  if (nchar(s) <= 12) return(s)
  pos <- gregexpr("-", s, fixed = TRUE)[[1]]
  if (pos[1] == -1) return(s)
  p <- pos[which.min(abs(pos - nchar(s)/2))]
  paste0(substr(s, 1, p), "\n", substr(s, p + 1, nchar(s)))
}

## Same drawing as fig5A_cellchat_concordance.R: CellChat's own labels hidden, nodes outlined,
## horizontal labels placed just outside each node.
circle_png <- function(M, file) {
  nm <- rownames(M)
  g  <- igraph::graph_from_adjacency_matrix(M, mode = "directed", weighted = TRUE)
  co <- scale(igraph::layout_(g, igraph::in_circle()))
  nrm <- function(v) 2*(v - min(v))/(max(v) - min(v)) - 1
  nx <- nrm(co[, 1]); ny <- nrm(co[, 2])
  png(file, width = CANVAS*DPI, height = CANVAS*DPI, res = DPI)
  par(xpd = TRUE, mar = rep(0.2, 4))
  netVisual_circle(M, weight.scale = TRUE, edge.weight.max = 1, title.name = NULL,
                   color.use = cell.type.colors[nm], vertex.size.max = VSIZE_MAX,
                   vertex.label.cex = CEX, vertex.label.color = "#00000000",
                   arrow.size = 0.5, margin = MARGIN)
  symbols(nx, ny, circles = rep(NODE_R, length(nm)), inches = FALSE, add = TRUE,
          fg = "grey25", lwd = 1.2)
  for (i in seq_along(nm)) {
    dx <- nx[i]; dy <- ny[i]; r <- sqrt(dx^2 + dy^2); ux <- dx/r; uy <- dy/r
    ## unlike Fig. 5A, labels near the top/bottom also lean away from the
    ## vertical axis, so two neighbouring top nodes never share label space
    hadj <- if (ux > 0.1) 0 else if (ux < -0.1) 1 else 0.5
    adj  <- if (abs(ux) > 0.5) c(hadj, 0.5) else c(hadj, if (uy > 0) 0 else 1)
    text(dx + GAP*ux, dy + GAP*uy, labels = wrap2(nm[i]), adj = adj,
         cex = CEX, col = INK, family = "Helvetica")
  }
  dev.off()
}

files <- character()
for (L in SET) {
  M <- mats(L)
  for (tool in names(M)) {
    f <- file.path(PARTS, sprintf("circle_%s_%s.png", gsub("|", "_", L, fixed = TRUE), tool))
    circle_png(M[[tool]], f); files <- c(files, f)
    cat(sprintf("  %-13s %-8s nodes=%d\n", L, tool, nrow(M[[tool]])))
  }
}
## Crop all ten to ONE shared box so every network is at the same scale
system2("python3", c("fig5_aggregation/supplementary/FigS4_crop_common.py", files))
ASP <- dim(readPNG(files[1]))[1] / dim(readPNG(files[1]))[2]   # height / width

## ---- panel F: per-LRM rho for these LRMs ----------------------------------
rho  <- as.data.table(read_parquet(file.path(D, "cellchat_perLRM_rho.parquet")))[basis == "cmean_raw"]
meds <- rho[, .(m = median(rho)), by = role]
sel  <- rho[lrm %in% c("Hgf|Met", SET)]
lev  <- rev(c("Hgf|Met", SET))
sel[, lab := factor(ifelse(lrm == "Hgf|Met", "Hgf-Met (Fig. 5A)", disp(lrm)),
                    levels = ifelse(lev == "Hgf|Met", "Hgf-Met (Fig. 5A)", disp(lev)))]
print(dcast(sel, lrm ~ role, value.var = "rho"))
print(meds)
rolecol <- c(sender = COL_OUT, receiver = COL_IN)
pF <- ggplot(sel, aes(rho, lab, colour = role)) +
  geom_vline(data = meds, aes(xintercept = m, colour = role), linetype = "dashed",
             linewidth = 0.35, show.legend = FALSE) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = rolecol, breaks = c("sender", "receiver"),
                      labels = c("by sender", "by receiver")) +
  scale_x_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, 0.2)) +
  labs(x = "Spearman correlation, NICHESv2 vs CellChat", y = NULL) +
  theme_classic(base_size = 6.5, base_family = "Helvetica") +
  theme(axis.text = element_text(colour = INK), axis.line = element_line(colour = INK, linewidth = 0.3),
        axis.ticks = element_line(colour = INK, linewidth = 0.3), legend.title = element_blank(),
        legend.position = "top", legend.key.size = unit(2.5, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 4, 2, 2))

## ---- assemble at final print size (170 mm wide) ---------------------------
W <- 170; CIRC <- 39; CIRCH <- CIRC*ASP; GAPX <- 3; HEAD <- 9; ROWH <- HEAD + CIRCH + 3; H <- 3*ROWH + 1
img <- function(f) rasterGrob(readPNG(f), interpolate = TRUE)
rho_of <- function(L, r) sel[lrm == L & role == r, rho]
draw_all <- function() {
  grid.newpage()
  pushViewport(viewport(width = unit(W, "mm"), height = unit(H, "mm")))
  slot <- 0
  for (k in seq_len(6)) {
    rowi <- (k - 1) %/% 2; coli <- (k - 1) %% 2
    x0 <- coli*(W/2); ytop <- H - rowi*ROWH
    grid.text(LETTERS[k], x = unit(x0 + 1, "mm"), y = unit(ytop - 2.5, "mm"),
              just = c("left", "center"), gp = gpar(fontsize = 9, fontface = "bold", fontfamily = "Helvetica"))
    if (k <= 5) {
      L <- SET[k]
      ## plotmath rho: R here has no cairo and a non-UTF-8 locale
      lab <- bquote(.(disp(L)) * "   sender " * rho * .(sprintf(" = %.2f, receiver ", rho_of(L, "sender"))) *
                    rho * .(sprintf(" = %.2f", rho_of(L, "receiver"))))
      grid.text(lab,
                x = unit(x0 + 6, "mm"), y = unit(ytop - 2.5, "mm"), just = c("left", "center"),
                gp = gpar(fontsize = 6.5, fontfamily = "Helvetica"))
      for (j in 1:2) {
        tool <- c("NICHESv2", "CellChat")[j]
        cx <- x0 + 3 + (j - 1)*(CIRC + GAPX) + CIRC/2
        grid.text(tool, x = unit(cx, "mm"), y = unit(ytop - 6, "mm"),
                  gp = gpar(fontsize = 6.5, fontface = "bold", fontfamily = "Helvetica"))
        f <- file.path(PARTS, sprintf("circle_%s_%s.png", gsub("|", "_", L, fixed = TRUE), tool))
        pushViewport(viewport(x = unit(cx, "mm"), y = unit(ytop - HEAD - CIRCH/2, "mm"),
                              width = unit(CIRC, "mm"), height = unit(CIRCH, "mm")))
        grid.draw(img(f)); popViewport()
      }
    } else {
      pushViewport(viewport(x = unit(x0 + 6, "mm"), y = unit(ytop - 4, "mm"),
                            width = unit(W/2 - 10, "mm"), height = unit(ROWH - 8, "mm"),
                            just = c("left", "top")))
      grid.draw(ggplotGrob(pF)); popViewport()
    }
  }
  popViewport()
}
png(paste0(OUTF, ".png"), width = W, height = H, units = "mm", res = 600, bg = "white")
draw_all(); dev.off()
## R's png() leaves no dpi tag; without one Word places the image at 96 dpi
system2("python3", c("-c", shQuote(sprintf(
  "from PIL import Image; f='%s.png'; Image.open(f).save(f, dpi=(600, 600))", OUTF))))
pdf(paste0(OUTF, ".pdf"), width = W/25.4, height = H/25.4, family = "Helvetica", useDingbats = FALSE)
draw_all(); dev.off()

cat(sprintf("S4: %d x %d mm -> %s\n", W, round(H), dirname(OUTF)))

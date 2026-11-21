## fig5_aggregation/fig5B_send_receive.R
## Fig. 5B: sending and receiving are properties of single cells and LRMs.
##   fig5B_send_receive  Hgf-Met, every cell with signal: ln(1 + summed outgoing
##                       score) vs ln(1 + summed incoming score); the top sending
##                       and top receiving cell types (01) colored
##   fig5B_lean_heatmap  mean polarity, out / (out + in), per cell type and LRM family
##                       (families from supplementary/inputs/TableS1_lrm_families.csv)
## Doublet and low-count types excluded. Rendered at the printed 50 mm width.
## Input : shared/agg_edge.parquet, cell_meta.parquet; fig5_aggregation/data/lrm_directionality.parquet
## Output: fig5_aggregation/panels/fig5B_{send_receive,lean_heatmap}.png
## Time  : about 45 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2); library(scales)})
setDTthreads(6)
source("fig5_aggregation/_style.R")
D <- block_dir("fig5_aggregation", "data")
dir.create(FINAL_DIR, showWarnings = FALSE, recursive = TRUE)

mm    <- function(x) x/25.4
W     <- mm(50)    # column width NW specified
H_SC  <- mm(60)    # scatter (square panel + legend below)
H_HM  <- mm(110)   # heatmap (47 rows need the height)
DPI   <- 600
BASE  <- 5         # rendered 1:1, so this IS the printed size
TINY  <- margin(1, 2, 1, 1)          # margins as small as possible
LRM_EX <- "Hgf|Met"

## ---- b1: per-cell sending vs receiving (Hgf-Met) ---------------------------
rk <- as.data.table(read_parquet(file.path(D,"lrm_directionality.parquet")))
cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select=c("cell","Type.6")))
ST <- rk[LRM==LRM_EX, top_sender]; RT <- rk[LRM==LRM_EX, top_receiver]

agg <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"),
        col_select=c("cell","LRM","score.out.sum","score.in.sum")))
d <- agg[LRM==LRM_EX]; d[cm, Type.6 := i.Type.6, on="cell"]; d <- d[!is_excluded(Type.6)]
d <- d[score.out.sum>0 | score.in.sum>0]
d[, `:=`(lo=log1p(score.out.sum), li=log1p(score.in.sum))]
lab_s <- paste0(ST," (ligand+)"); lab_r <- paste0(RT," (receptor+)")
d[, role := fifelse(Type.6==ST, lab_s, fifelse(Type.6==RT, lab_r, "other cell types"))]
d[, role := factor(role, levels=c("other cell types", lab_s, lab_r))]
setorder(d, role)
cols <- setNames(c("grey70", COL_OUT, COL_IN), levels(d$role))
lim <- max(d$lo, d$li)

pB1 <- ggplot(d, aes(lo, li, colour=role)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey35", linewidth=0.25) +
  geom_point(size=0.18, alpha=0.35) +
  scale_colour_manual(values=cols) +
  guides(colour=guide_legend(ncol=1, override.aes=list(size=1.1, alpha=1))) +
  coord_equal(xlim=c(0,lim), ylim=c(0,lim)) +
  pure_theme(BASE) +
  theme(axis.line  = element_line(colour=INK, linewidth=0.3),
        axis.ticks = element_line(colour=INK, linewidth=0.3),
        legend.position="bottom", legend.direction="vertical",
        legend.justification="left", legend.margin=margin(t=1, b=0),
        legend.key.size=unit(0.55,"lines"), plot.margin=TINY)
save_final(pB1, "fig5B_send_receive", w=W, h=H_SC, dpi=DPI)

## ---- b3: directional lean, cell type x LRM class ---------------------------
## LRM families come from the curated table (one family per LRM, assigned by the
## ligand's molecular family; reviewed by NW 2026-09-28). It replaced a gene-name
## prefix rule that left ~30 clear family members in "Other".
lrm <- fread("fig5_aggregation/supplementary/inputs/TableS1_lrm_families.csv")[, .(LRM, cls = family)]
stopifnot(!anyDuplicated(lrm$LRM), all(unique(agg$LRM) %in% lrm$LRM))
setnames(agg, c("score.out.sum","score.in.sum"), c("o","i"))
agg[lrm[, .(LRM, cls)], cls := i.cls, on="LRM"]; agg[, LRM := NULL]
agg[cm, Type.6 := i.Type.6, on="cell"]; agg[, cell := NULL]
agg <- agg[!is_excluded(Type.6) & (o>0 | i>0)]
agg[, pol := o/(o+i)]

mp <- agg[, .(m=mean(pol)), by=Type.6][order(m)]
cls.ord <- agg[, .(bf=mean(pol>0 & pol<1)), by=cls][order(bf), cls]
hm <- agg[, .(m=mean(pol)), by=.(cls, Type.6)]
hm[, Type.6 := factor(Type.6, levels=mp$Type.6)]; hm[, cls := factor(cls, levels=cls.ord)]

pB3 <- ggplot(hm, aes(cls, Type.6, fill=m)) +
  geom_tile(colour="white", linewidth=0.15) +
  scale_fill_gradient2(low=COL_IN, mid="grey92", high=COL_OUT, midpoint=0.5,
                       limits=c(0.25,0.75), oob=scales::squish,
                       breaks=c(0.25,0.5,0.75), labels=c("R","bal","S"), name=NULL,
                       guide=guide_colourbar(direction="horizontal", ticks=FALSE,
                         barwidth=unit(5,"lines"), barheight=unit(0.35,"lines"))) +
  scale_x_discrete(expand=c(0,0)) + scale_y_discrete(expand=c(0,0)) +
  pure_theme(BASE) +
  theme(axis.text.y = element_text(size=BASE, colour=INK),
        axis.text.x = element_text(size=BASE, colour=INK, angle=35, hjust=1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position="top", legend.justification="right",
        legend.margin=margin(b=1), plot.margin=TINY)
save_final(pB3, "fig5B_lean_heatmap", w=W, h=H_HM, dpi=DPI)

cat(sprintf("b1 cells: %d | b3 %d types x %d classes | row pitch %.2f mm\n",
            nrow(d), nrow(mp), length(cls.ord), 110*0.88/nrow(mp)))
message("done")

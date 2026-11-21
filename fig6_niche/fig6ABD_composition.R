## fig6_niche/fig6ABD_composition.R
## Fig. 6A, 6B and 6D: neighborhood composition, Regeneration (Day 7) vs
## Homeostasis (Day 0).
##   fig6A_heatmap    Day 7 - Day 0 composition matrix (from 01). Cell types other than
##                    the transitional trio with < 30 cells at Day 0 or Day 7 are not
##                    drawn (values not recomputed); color cap = 98th percentile of
##                    |difference|. Rows and columns share one order, so only rows
##                    are labeled.
##   fig6B_niche_bar  the 10 most common neighbor types (doublet and low-count types
##                    not shown) of Day-7 transitional epithelial cells, as mean
##                    fractions of all neighbors
##   fig6D_seg_<section>  the transitional trio in two Day 0 and two Day 7 sections,
##                    at one common scale, oriented as in TissuePlex
## fig6D_trio_legend is written but not used (Fig. 6D uses fig6D_celltype_key from
## fig6CD_keys.R). Rendered at printed size.
## Input : fig6_niche/data/composition_matrices.rds; shared/cell_meta.parquet,
##         nbr_composition.parquet, pplr.plotting.Robj
## Output: fig6_niche/panels/fig6A_heatmap.png, fig6B_niche_bar.png, fig6D_seg_<section>.png (4),
##         fig6D_trio_legend.png
## Time  : about 15 seconds

source("config/paths.R")
suppressMessages({library(sf); library(data.table); library(arrow); library(ggplot2)
                  library(scales)}); setDTthreads(6)
source("fig6_niche/_style.R")
source("shared/palette_celltype.R")
D <- block_dir("fig6_niche", "data")
dir.create(FINAL_DIR, showWarnings = FALSE, recursive = TRUE)

mm    <- function(x) x/25.4
W_HM  <- mm(93); H_HM <- mm(76) # heatmap = its footprint in Fig. 6A (place at 100%);
                                # 38 rows at ~1.8 mm pitch for 5 pt labels
W_NB  <- mm(89); H_NB <- mm(38) # niche bar 70:30; width matches the heatmap
DPI   <- 600
BASE  <- 4.5                    # rendered 1:1 -> printed size
TINY  <- margin(1, 2, 1, 1)
TRIO  <- c("Transitional-Epithelium","Transitional-Fibroblasts","Transitional-Macrophage")

## ---- 1. Fig. 6A: Regeneration - Homeostasis difference heatmap ------------
x   <- readRDS(file.path(D,"composition_matrices.rds"))
ord <- x$ord
dif <- x$mats[["Day 7"]] - x$mats[["Day 0"]]
## DISPLAY filter (NW 2026-10-26, for >=5 pt labels in Fig. 6A): hide non-
## transitional types with < 30 cells at Day 0 or Day 7, whose Day7-Day0
## difference rests on too few cells. The transitional trio is kept although
## rare at Day 0, because that absence is the finding. Values are NOT
## recomputed; hidden types simply are not drawn (rows or columns).
cmh <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select=c("Type.6","Timepoint")))
nt  <- dcast(cmh[Type.6 %in% ord & Timepoint %in% c("Day 0","Day 7"), .N, by=.(Type.6,Timepoint)],
             Type.6 ~ Timepoint, value.var="N", fill=0)
hide <- nt[pmin(`Day 0`, `Day 7`) < 30 & !Type.6 %in% TRIO, Type.6]
cat("heatmap hides", length(hide), "types:", paste(hide, collapse=", "), "\n")
ord <- setdiff(ord, hide)
dif <- dif[ord, ord]

dt <- as.data.table(as.table(dif)); setnames(dt, c("focal","neighbour","d"))
dt[, `:=`(focal=factor(focal, levels=ord), neighbour=factor(neighbour, levels=ord))]
M <- as.numeric(quantile(abs(dt$d), 0.98, na.rm=TRUE))

pD1 <- ggplot(dt, aes(neighbour, focal, fill=d)) + geom_tile() +
  scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0,
                       limits=c(-M, M), oob=squish, na.value="grey85", name=NULL,
                       breaks=c(-0.05, 0, 0.05),
                       guide=guide_colourbar(direction="horizontal", ticks=FALSE,
                         barwidth=unit(6,"lines"), barheight=unit(0.35,"lines"))) +
  ## columns follow the SAME clustered order as the rows, so labelling the y
  ## axis alone defines both and frees ~35 mm that vertical x labels would eat
  scale_x_discrete(labels=NULL, expand=c(0,0)) +
  ## y reversed so rows run top-to-bottom in the SAME order as columns run
  ## left-to-right (ggplot draws the first y level at the bottom); the
  ## self-neighbour diagonal then runs top-left -> bottom-right (2026-10-26)
  scale_y_discrete(limits=rev(levels(dt$focal)), expand=c(0,0)) +
  pure_theme(BASE) +
  theme(axis.text.x=element_blank(),
        axis.text.y=element_text(size=5, colour=INK),   # 38 rows, 5 pt at 100%
        legend.text=element_text(size=5, colour=INK),
        axis.line=element_blank(), axis.ticks=element_blank(),
        legend.position="top", legend.justification="right",
        legend.margin=margin(b=1), plot.margin=TINY)
save_final(pD1, "fig6A_heatmap", w=W_HM, h=H_HM, dpi=DPI)

## ---- 2. Fig. 6B: Day-7 Transitional-Epithelium niche bar ------------------
sc  <- arrow::schema(arrow::open_dataset(file.path(SHARED, "nbr_composition.parquet")))
pc  <- grep("neighbor\\.prop$", names(sc), value=TRUE)
cm  <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
        col_select=c("cell","Type.6","Timepoint","TMA")))
foc <- cm[Type.6=="Transitional-Epithelium" & Timepoint=="Day 7", .(cell)]
comp <- as.data.table(read_parquet(file.path(SHARED, "nbr_composition.parquet"), col_select=c("cell",pc)))
comp <- comp[foc, on="cell", nomatch=0]
mn <- sort(colMeans(comp[, ..pc]), decreasing=TRUE)
## top 10 DISPLAYED neighbours exclude doublet / low-count annotations (as every
## other panel does); fractions stay shares of ALL neighbours. LowCount-Endo was
## 9th before this filter (NW 2026-10-26).
nb <- data.table(neighbour=gsub("\\.","-", sub("\\.neighbor\\.prop$","", names(mn))),
                 frac=as.numeric(mn))
nb <- nb[!is_excluded(neighbour)][1:10]
nb[, neighbour := factor(neighbour, levels=rev(neighbour))]

pD2 <- ggplot(nb, aes(frac, neighbour, fill=neighbour)) +
  geom_col(width=0.72, show.legend=FALSE) +
  geom_text(aes(label=sprintf("%.2f", frac)), hjust=-0.18, size=BASE*0.30, colour=INK) +
  scale_fill_manual(values=cell.type.colors) +
  scale_x_continuous(breaks=c(0,0.1,0.2), expand=expansion(mult=c(0,0.16))) +
  pure_theme(BASE) +
  theme(axis.line=element_line(colour=INK, linewidth=0.25),   # regular weight
        axis.ticks=element_line(colour=INK, linewidth=0.25),
        axis.ticks.y=element_blank(), plot.margin=TINY)
save_final(pD2, "fig6B_niche_bar", w=W_NB, h=H_NB, dpi=DPI)

## ---- 3. Fig. 6D: spatial before/after, four pucks at ONE common scale -----
GRID <- c("PNX0_M1_Sp","PNX7_M1_Sp","PNX0_F1_Ad","PNX7_F1_Ad")
message("loading segmentation object ...")
load(file.path(SHARED, "pplr.plotting.Robj"))   # -> pplr.plotting
sub <- pplr.plotting[pplr.plotting$TMA %in% GRID, c("cell","TMA","geometry")]
sub$Type.6 <- cm$Type.6[match(sub$cell, cm$cell)]
sub$hl <- factor(ifelse(sub$Type.6 %in% TRIO, sub$Type.6, "other"), levels=c(TRIO,"other"))
Mt <- matrix(c(0,1,1,0),2,2); Ry <- matrix(c(1,0,0,-1),2,2)
st_geometry(sub) <- st_geometry(sub) * Mt
st_geometry(sub) <- st_geometry(sub) * Ry

## one common square window so all four tissues are drawn at identical scale
half <- max(vapply(GRID, function(p) { b <- st_bbox(sub[sub$TMA==p, ])
  max(b$xmax-b$xmin, b$ymax-b$ymin)/2 }, numeric(1))) * 1.02
pal  <- c(cell.type.colors[TRIO], other="grey35")   # readable at 29 mm
dark <- theme_void() + theme(
  plot.background=element_rect(fill="black", colour=NA),
  panel.background=element_rect(fill="black", colour=NA),
  legend.position="none", plot.margin=margin(0,0,0,0))

for (p in GRID) {
  s <- sub[sub$TMA==p, ]; s <- s[order(s$hl != "other"), ]      # trio drawn on top
  b <- st_bbox(s); cx <- (b$xmax+b$xmin)/2; cy <- (b$ymax+b$ymin)/2
  g <- ggplot(s) + geom_sf(aes(fill=hl), colour=NA) +
    scale_fill_manual(values=pal, drop=FALSE) +
    coord_sf(xlim=c(cx-half, cx+half), ylim=c(cy-half, cy+half), expand=FALSE) + dark
  ggsave(file.path(FINAL_DIR, sprintf("fig6D_seg_%s.png", p)), g,
         width=mm(29), height=mm(29), dpi=DPI, bg="black")
  message(sprintf("  final -> fig6D_seg_%s.png  (%d TransEpi)", p,
                  sum(s$Type.6=="Transitional-Epithelium", na.rm=TRUE)))
}

## ---- 4. trio colour key (white on black; not used, see fig6CD_keys.R) ---
kl <- ggplot(data.frame(hl=factor(c(TRIO,"other"), levels=c(TRIO,"other"))),
             aes(0, 0, fill=hl)) + geom_tile() +
  scale_fill_manual(values=pal, name=NULL,
                    guide=guide_legend(nrow=2, byrow=TRUE,
                      keywidth=unit(0.5,"lines"), keyheight=unit(0.5,"lines"))) +
  theme_void() + theme(legend.position="bottom",
    legend.text=element_text(colour="white", size=BASE),
    plot.background=element_rect(fill="black", colour=NA),
    panel.background=element_rect(fill="black", colour=NA), plot.margin=margin(0,0,0,0))
ggsave(file.path(FINAL_DIR,"fig6D_trio_legend.png"), cowplot::get_legend(kl),
       width=mm(60), height=mm(10), dpi=DPI, bg="black")

cat("\nDay-7 TransEpi niche (top 10):\n"); print(nb[order(-frac)])
message("done")

## fig5_aggregation/fig5C_maps.R
## Fig. 5C (bottom): Hgf-Met neighborhood scores in section PNX7_F1_Ad, drawn on the
## segmented cells: in | out (what NICHES v1 could aggregate) and cross | total (the
## whole neighborhood). Value = summed score of that edge category / all edges in
## the cell's neighborhood (score.*.mean). One shared log10 viridis scale, limits =
## 1st-99th percentile of nonzero total scores; cells with no signal grey45; frame =
## 0.1-99.9% of cell centroids + 1%. Cells oriented as in TissuePlex (transpose,
## then flip y). The color bar is a separate file.
## Input : shared/agg_edge.parquet, pplr.plotting.Robj
## Output: fig5_aggregation/panels/fig5C_seg_{in,out,cross,total}.png, fig5C_colourbar.png
## Time  : about 20 seconds

source("config/paths.R")
suppressMessages({library(sf); library(data.table); library(arrow); library(ggplot2)})
setDTthreads(6)
source("fig5_aggregation/_style.R")
D <- block_dir("fig5_aggregation", "data")
dir.create(FINAL_DIR, showWarnings = FALSE, recursive = TRUE)

LRM_EX <- "Hgf|Met"; PUCK <- "PNX7_F1_Ad"
TILE_W <- 57/25.4        # mm -> in; two tiles across ~ 115 mm (Fig. 5C width)
DPI    <- 600
CATS   <- c(`in`="score.in.mean", out="score.out.mean",
            cross="score.cross.mean", total="score.total.mean")

agg <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"),
        col_select=c("cell","LRM", unname(CATS))))
agg <- agg[LRM==LRM_EX]

message("loading segmentation object ...")
load(file.path(SHARED, "pplr.plotting.Robj"))   # -> pplr.plotting (sf)
sub <- pplr.plotting[pplr.plotting$TMA==PUCK, c("cell","geometry")]
for (v in unname(CATS)) {
  x <- agg[[v]][match(sub$cell, agg$cell)]; x[is.na(x)] <- 0; sub[[v]] <- x
}

## orient to match TissuePlex / Xenium explorer: transpose then flip y
Mt <- matrix(c(0,1,1,0),2,2); Ry <- matrix(c(1,0,0,-1),2,2)
st_geometry(sub) <- st_geometry(sub) * Mt
st_geometry(sub) <- st_geometry(sub) * Ry

## Frame = the tissue, not st_bbox(): a few stray segmentation specks far from
## the section otherwise widen the frame and leave wide black margins. Use the
## 0.1-99.9% range of cell centroids plus a 1% pad; specks outside are clipped.
cen <- suppressWarnings(st_coordinates(st_centroid(st_geometry(sub))))
qx  <- quantile(cen[,1], c(0.001, 0.999)); qy <- quantile(cen[,2], c(0.001, 0.999))
pad <- 0.01*max(diff(qx), diff(qy))
XL  <- unname(qx + c(-pad, pad)); YL <- unname(qy + c(-pad, pad))
asp <- diff(XL)/diff(YL)                                    # tissue aspect (w/h)

## LOG colour scale (2026-10-23): scores are heavy-tailed (non-zero median
## ~0.03, max ~3.7), so on a linear scale most cells sat in the darkest purple.
## Shared limits = 1st-99th percentile of the non-zero TOTAL scores; values
## outside take the end colours. Zero cells are grey (log(0) undefined anyway).
tot <- sub[[CATS[["total"]]]]; tot <- tot[tot > 0]
LIM <- as.numeric(quantile(tot, c(0.01, 0.99)))
BRK <- c(0.01, 0.1, 1); BRK <- BRK[BRK >= LIM[1] & BRK <= LIM[2]]   # 3 ticks (NW)

dark <- theme_void() + theme(
  plot.background  = element_rect(fill="black", colour=NA),
  panel.background = element_rect(fill="black", colour=NA),
  legend.position  = "none",
  plot.margin      = margin(0,0,0,0))

for (nm in names(CATS)) {
  v <- sub[[CATS[[nm]]]]
  s <- sub; s$plotval <- ifelse(v > 0, v, NA)               # no signal -> grey
  p <- ggplot(s) + geom_sf(aes(fill=plotval), colour=NA) +
    ## zero cells mid-grey (was grey10): near-black was indistinguishable from
    ## viridis' dark purple, so the in/out vs whole-neighbourhood coverage
    ## difference was invisible (advisor comment C100, 2026-10-23)
    scale_fill_viridis_c(trans="log10", limits=LIM, oob=scales::squish, na.value="grey45") +
    coord_sf(xlim=XL, ylim=YL, expand=FALSE) + dark
  ggsave(file.path(FINAL_DIR, sprintf("fig5C_seg_%s.png", nm)), p,
         width=TILE_W, height=TILE_W/asp, dpi=DPI, bg="black")
  message(sprintf("  final -> fig5C_seg_%s.png  (%.1f%% of cells with signal)",
                  nm, 100*mean(v > 0)))
}

## shared colour bar, VERTICAL (separate file, white on black to match the maps)
cb <- ggplot(data.frame(x=LIM, y=1), aes(x, y, fill=x)) + geom_raster() +
  scale_fill_viridis_c(trans="log10", limits=LIM, breaks=BRK, labels=format(BRK, drop0trailing=TRUE),
    oob=scales::squish, name=NULL,
    guide=guide_colourbar(direction="vertical", ticks=FALSE,
      barwidth=unit(0.45,"lines"), barheight=unit(8,"lines"))) +
  theme_void() + theme(
    legend.position="right", legend.text=element_text(colour="white", size=5),
    legend.ticks=element_blank(),
    plot.background=element_rect(fill="black", colour=NA),
    panel.background=element_rect(fill="black", colour=NA), plot.margin=margin(0,0,0,0))
ggsave(file.path(FINAL_DIR,"fig5C_colourbar.png"),
       cowplot::get_legend(cb), width=14/25.4, height=42/25.4, dpi=DPI, bg="black")

cat(sprintf("\nexemplar %s on %s | shared LOG scale %.4f-%.3f (1st-99th pct of non-zero total) | breaks %s | tissue aspect %.3f\n",
            LRM_EX, PUCK, LIM[1], LIM[2], paste(BRK, collapse=","), asp))
cat(sprintf("tile %.0f x %.0f mm -> 2x2 grid = %.0f x %.0f mm\n",
            TILE_W*25.4, TILE_W/asp*25.4, 2*TILE_W*25.4, 2*TILE_W/asp*25.4))
message("done")

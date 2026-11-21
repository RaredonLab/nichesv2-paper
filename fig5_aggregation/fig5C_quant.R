## fig5_aggregation/fig5C_quant.R
## Fig. 5C (top):
##   fig5C_composition  share of all neighborhood edges (bars) and of summed score
##                      (circles) in each of the five edge categories
##   fig5C_coverage     per LRM, fraction of cells with a neighborhood value from
##                      in + out edges only (x) vs the whole neighborhood (y); 558
##                      points, dashed y = x, loess fit
## Column sums are computed by arrow, so the 94.6M-row table is never loaded whole.
## Input : shared/agg_edge.parquet; fig5_aggregation/data/coverage.parquet
## Output: fig5_aggregation/panels/fig5C_{composition,coverage}.png
## Time  : about 5 seconds

source("config/paths.R")
suppressMessages({library(arrow); library(dplyr); library(data.table); library(ggplot2)})
setDTthreads(6)
source("fig5_aggregation/_style.R")
D <- block_dir("fig5_aggregation", "data")
dir.create(FINAL_DIR, showWarnings = FALSE, recursive = TRUE)

mm   <- function(x) x/25.4
W    <- mm(50); DPI <- 600
BASE <- 4.5                            # rendered 1:1 -> printed size
TINY <- margin(1, 3, 1, 1)

## ---- 1. edge-category composition: edges (bars) + signal (circles) ---------
## summed with arrow so the 94.6M-row table is never materialised in memory
res <- open_dataset(file.path(SHARED, "agg_edge.parquet")) |> summarise(
  n_in=sum(count.in, na.rm=TRUE), n_out=sum(count.out, na.rm=TRUE),
  n_cross=sum(count.cross, na.rm=TRUE), n_self=sum(count.self.autocrine, na.rm=TRUE),
  n_other=sum(count.other.autocrine, na.rm=TRUE),
  s_in=sum(score.in.sum, na.rm=TRUE), s_out=sum(score.out.sum, na.rm=TRUE),
  s_cross=sum(score.cross.sum, na.rm=TRUE), s_self=sum(score.self.autocrine.sum, na.rm=TRUE),
  s_other=sum(score.other.autocrine.sum, na.rm=TRUE)) |> collect()
n <- as.numeric(unlist(res[1, 1:5])); s <- as.numeric(unlist(res[1, 6:10]))
cp <- data.table(cat=c("in","out","cross","self.autocrine","other.autocrine"),
                 edges=n/sum(n), signal=s/sum(s))
cp[, cat := factor(cat, levels=cat[order(edges)])]        # largest at the top

pC1 <- ggplot(cp, aes(y=cat)) +
  geom_col(aes(x=edges, fill=cat), width=0.68, show.legend=FALSE) +
  geom_point(aes(x=signal), shape=21, size=0.8, stroke=0.3,
             fill="white", colour=INK, show.legend=FALSE) +
  scale_fill_manual(values=CAT_COLS) +
  ## panel starts slightly left of 0 so the self.autocrine marker (0.007) is
  ## drawn whole; ticks still read 0 .. 0.75
  scale_x_continuous(limits=c(-0.022, 0.80), breaks=c(0, 0.25, 0.5, 0.75),
                     expand=c(0, 0)) +
  pure_theme(BASE) +
  theme(axis.line=element_line(colour=INK, linewidth=0.25),   # regular weight
        axis.ticks=element_line(colour=INK, linewidth=0.25),
        axis.ticks.y=element_blank(), plot.margin=TINY)
save_final(pC1, "fig5C_composition", w=W, h=mm(29), dpi=DPI)

## ---- 2. microenvironment coverage: NICHESv1 (x) vs NICHESv2 (y) ------------
cov <- as.data.table(read_parquet(file.path(D,"coverage.parquet")))
pC2 <- ggplot(cov, aes(cov_dir, cov_full)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey35", linewidth=0.25) +
  geom_point(size=0.25, alpha=0.4, colour=COL_OUT) +
  geom_smooth(method="loess", formula=y~x, se=TRUE,
              colour=INK, linewidth=0.4, fill="grey75") +
  coord_cartesian(xlim=c(0,1), ylim=c(0,1)) +
  scale_x_continuous(breaks=c(0,0.5,1), expand=expansion(mult=0.02)) +
  scale_y_continuous(breaks=c(0,0.5,1), expand=expansion(mult=0.02)) +
  pure_theme(BASE) +
  theme(axis.line=element_line(colour=INK, linewidth=0.3),
        axis.ticks=element_line(colour=INK, linewidth=0.3), plot.margin=TINY)
save_final(pC2, "fig5C_coverage", w=W, h=mm(38), dpi=DPI)

cat("\nedge vs signal share (%):\n")
print(cp[order(-edges), .(cat, edges=round(100*edges,1), signal=round(100*signal,1))])
cat(sprintf("\ncoverage medians: v1 %.3f | v2 %.3f (%d pathways)\n",
            median(cov$cov_dir), median(cov$cov_full), nrow(cov)))
message("done")

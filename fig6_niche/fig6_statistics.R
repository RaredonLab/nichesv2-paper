## fig6_niche/fig6_statistics.R
## Prints every value the manuscript reports for Figure 6 (neighborhood composition
## and the transitional niche), each labeled with where it appears. Makes no plots.
## Run it after 01_composition_matrices.R.
## Time  : about 5 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)})
D <- block_dir("fig6_niche", "data")
TRIO <- c("Transitional-Epithelium", "Transitional-Fibroblasts", "Transitional-Macrophage")

pct <- function(x, d = 1) sprintf(paste0("%.", d, "f%%"), 100 * x)
cat("\n== Figure 6 ==\n\n")

cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select = c("cell", "Type.6", "Timepoint")))
cm[, Timepoint := as.character(Timepoint)]
share <- function(type, tp) cm[Timepoint == tp, mean(Type.6 %in% type)]

## ---- A: composition change, Day 7 minus Day 0 --------------------------------
x <- readRDS(file.path(D, "composition_matrices.rds"))
dif <- x$mats[["Day 7"]] - x$mats[["Day 0"]]
nt <- dcast(cm[Type.6 %in% x$ord & Timepoint %in% c("Day 0", "Day 7"), .N, by = .(Type.6, Timepoint)],
            Type.6 ~ Timepoint, value.var = "N", fill = 0)
hide <- nt[pmin(`Day 0`, `Day 7`) < 30 & !Type.6 %in% TRIO, Type.6]
shown <- setdiff(x$ord, hide)
say("Methods, Neighborhood aggregation analyses", "cell types in the composition matrices", length(x$ord))
say("Fig. 6 legend A; Methods", "cell types drawn", sprintf("%d of %d", length(shown), length(x$ord)))
say("Fig. 6 legend A", "color cap (98th percentile of |difference|)", sprintf("±%.3f", quantile(abs(dif[shown, shown]), 0.98)))
say("Results, Fig. 6 paragraph 1", "interstitial macrophages, share of all cells, Day 0 -> Day 7",
    sprintf("%s -> %s", pct(share("Interstitial-Macrophages", "Day 0")), pct(share("Interstitial-Macrophages", "Day 7"))))

## ---- transitional epithelium ---------------------------------------------------
say("Results, Fig. 6 paragraph 2", "transitional epithelial cells at Day 0",
    sprintf("%d of %s cells", cm[Timepoint == "Day 0" & Type.6 == TRIO[1], .N], format(cm[Timepoint == "Day 0", .N], big.mark = ",")))
say("Results, Fig. 6 paragraph 2", "transitional epithelial cells at Day 7, share of cells", pct(share(TRIO[1], "Day 7")))

## ---- B: the Day-7 transitional epithelial niche --------------------------------
foc <- cm[Type.6 == TRIO[1] & Timepoint == "Day 7", cell]
col <- function(t) paste0(gsub("-", ".", t), ".neighbor.prop")
pc  <- grep("\\.neighbor\\.prop$", names(read_parquet(file.path(SHARED, "nbr_composition.parquet"), as_data_frame = FALSE)$schema), value = TRUE)
comp <- as.data.table(read_parquet(file.path(SHARED, "nbr_composition.parquet"), col_select = c("cell", dplyr::all_of(pc))))[cell %in% foc]
mn <- colMeans(comp[, ..pc])
nb <- data.table(type = gsub("\\.", "-", sub("\\.neighbor\\.prop$", "", names(mn))), frac = mn)[order(-frac)]
two <- sum(mn[col(TRIO[2:3])])
say("Fig. 6 legend B", "Day-7 transitional epithelial cells (n)", format(length(foc), big.mark = ","))
say("Fig. 6 legend B", "top neighbor types shown (doublet/low-count excluded)",
    paste(head(nb[!is_excluded(type)], 3)[, sprintf("%s %.2f", type, frac)], collapse = "; "))
say("Results, Fig. 6 paragraph 2", "transitional fibroblasts + macrophages, share of neighbors", pct(two, 0))
say("Results, Fig. 6 paragraph 2", "... relative to their share of all Day-7 cells",
    sprintf("%.1f times (%s)", two / share(TRIO[2:3], "Day 7"), pct(share(TRIO[2:3], "Day 7"))))
cat("\n")

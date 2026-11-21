## fig3_scoring/fig3_statistics.R
## Prints every value the manuscript reports for Figure 3 (scoring settings) and
## for Additional file 1: Figs. S1 and S2, each labeled with where it appears.
## Makes no plots. Run it last: it reads the outputs of 01_extract_scores.R,
## 02_setting_agreement.R and supplementary/FigS2_step1 and step2, plus
## shared/cell_meta.parquet.
## Time  : about 10 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)})
D <- block_dir("fig3_scoring", "data")
TB <- block_dir("fig3_scoring", "tables")
SHM <- file.path(SHARED, "cell_meta.parquet")
SECTION <- "PNX7_F1_Ad"
pct <- function(x, d = 0) sprintf(paste0("%.", d, "f%%"), 100 * x)
cat("\n== Figure 3 and Additional file 1: Figs. S1, S2 ==\n\n")

## ---- LRMs and the fixed edge sample ------------------------------------------
tot  <- fread(file.path(D, "lrm_total_wide.csv"))
smp  <- readRDS(file.path(D, "sample_edges.rds"))
sc   <- unique(as.data.table(read_parquet(file.path(D, "score_raw_product.parquet"), col_select = c("edge", "LRM"))))
nedg <- sc[, .(n = uniqueN(edge)), by = LRM]
keep <- nedg[n >= 200, LRM]
say("Fig. 3 legend (D); Methods", "LRMs scored in the atlas", nrow(tot))
say("Methods, Scoring-setting comparison", "edges in the fixed random sample", format(length(smp), big.mark = ","))
say("Methods, Scoring-setting comparison", "LRMs with >= 200 sampled edges", sprintf("%d of %d", length(keep), nrow(tot)))
say("Fig. 3 legend (D); Fig. S2 legend", "(edge, LRM) pairs in those LRMs",
    sprintf("%.1f million", sc[LRM %in% keep, .N] / 1e6))

## ---- agreement between settings (02_setting_agreement.R) -----------------------------------------
ag <- fread(file.path(TB, "concordance_edge_vs_aggregate.csv"))
say("Results, Fig. 3 paragraph 3; Methods", "LRM-level Spearman, lowest of all 6 setting pairs", sprintf("%.3f", min(ag$aggregate_level)))
med <- function(p) sprintf("%.2f", ag[pair == p, perLRM_median])
say("Results, Fig. 3 paragraph 3; Methods", "edge-level median, raw-product vs norm-product",  med("raw.prod vs norm.prod"))
say("Methods, Scoring-setting comparison", "edge-level median, raw-minimum vs norm-minimum",  med("raw.min vs norm.min"))
say("Methods, Scoring-setting comparison", "edge-level median, norm-product vs norm-minimum", med("norm.prod vs norm.min"))
say("Methods, Scoring-setting comparison", "edge-level median, raw-product vs raw-minimum",   med("raw.prod vs raw.min"))

## ---- exemplar screen for Fig. 3C (PNX7_F1_Ad) ----------------------------------
ps <- fread(file.path(D, "exemplar_screen_PNX7F1Ad.csv"))
dense <- ps[n_edges >= 20000][order(cor_raw_norm)]
say("Results, Fig. 3 paragraph 2", "LRMs screened in the section", nrow(ps))
say("Methods, Scoring-setting comparison", "LRMs with >= 20,000 edges in the section", sprintf("%d of %d", nrow(dense), nrow(ps)))
say("Methods, Scoring-setting comparison", "rank (lowest correlation) of Tgfb1-Tgfbr2, Hgf-Cd44",
    sprintf("%d, %d of %d", match("Tgfb1|Tgfbr2", dense$LRM), match("Hgf|Cd44", dense$LRM), nrow(dense)))

## ---- regions in PNX7_F1_Ad (same k-means as Fig. S1) ------------------------------
cm <- as.data.table(read_parquet(SHM, col_select = c("cell", "x", "y", "TMA", "Type.6", "nCount_Xenium")))[TMA == SECTION]
setnames(cm, "nCount_Xenium", "nCount"); setorder(cm, cell)
set.seed(1); km <- kmeans(cm[, .(x, y)], centers = 3, nstart = 10)
cm[, region := km$cluster]
reg <- cm[, .(n = .N, mean_nCount = round(mean(nCount)), top = names(sort(table(Type.6), decreasing = TRUE))[1]), by = region]
hi <- reg[which.max(mean_nCount)]; lo <- reg[which.min(mean_nCount)]; big <- reg[which.max(n)]
say("Methods; Fig. S1 legend", "region emphasized under raw scoring", sprintf("mean %d transcripts/cell, mostly %s", hi$mean_nCount, hi$top))
say("Methods; Fig. S1 legend", "region emphasized under normalized scoring", sprintf("mean %d transcripts/cell, mostly %s", lo$mean_nCount, lo$top))
say("Fig. S1 legend", "largest region", sprintf("mean %d transcripts/cell", big$mean_nCount))

## ---- transcript depth and score (Fig. S2 step 1) -----------------------------------------
dv <- fread(file.path(TB, "s10_depth_variance_by_lrm.csv"))
dv <- dv[, .(n = .N, r2 = mean(r2_both), rho = median(rho_count), neg = sum(rho_count < 0), uf = mean(unique_feature)), by = setting]
g <- function(s, v) dv[setting == s][[v]]
say("Methods, Scoring-setting comparison", "variance with depth, norm-product / norm-minimum",
    sprintf("%s / %s", pct(g("norm_product", "r2")), pct(g("norm_minimum", "r2"))))
say("Methods, Scoring-setting comparison", "median rho with count depth, norm-product / norm-minimum",
    sprintf("%.2f / %.2f", g("norm_product", "rho"), g("norm_minimum", "rho")))
say("Methods, Scoring-setting comparison", "LRMs with negative rho, normalized settings",
    sprintf("%d and %d of %d", g("norm_product", "neg"), g("norm_minimum", "neg"), g("norm_product", "n")))
say("Methods, Scoring-setting comparison", "variance with depth, raw-product / raw-minimum",
    sprintf("%s / %s", pct(g("raw_product", "r2")), pct(g("raw_minimum", "r2"))))
say("Methods, Scoring-setting comparison", "median rho with count depth, raw-product / raw-minimum",
    sprintf("%.2f / %.2f", g("raw_product", "rho"), g("raw_minimum", "rho")))
say("Fig. S2 legend", "variance from detected genes alone, largest setting", pct(max(dv$uf), 1))
mm <- as.data.table(read_parquet(SHM, col_select = c("nCount_Xenium", "nFeature_Xenium")))[nCount_Xenium > 0 & nFeature_Xenium > 0]
say("Methods; Fig. S2 legend", "r, log count vs log detected genes (cells)",
    sprintf("%.2f", cor(log10(mm$nCount_Xenium), log10(mm$nFeature_Xenium))))

## ---- within cell-type pair (Fig. S2 step 2) ----------------------------------------------
wp <- fread(file.path(TB, "s13_within_pair_rho.csv"))
say("Results, Fig. 3 paragraph 4; Methods", "cell-type pairs (Vector Types) with >= 1,000 sampled edges", nrow(wp))
say("Methods; Fig. S2 legend", "pairs with positive correlation", sprintf("%d of %d", sum(wp$rho > 0), nrow(wp)))
say("Methods; Fig. S2 legend", "median correlation", sprintf("%.2f", median(wp$rho)))
cat("\n")

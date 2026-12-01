## fig5_aggregation/fig5_statistics.R
## Prints every value the manuscript reports for Figure 5 (aggregation, CellChat
## comparison, send/receive polarity, edge categories) and for Additional file 1:
## Figs. S4 and S5 and Additional file 2: Table S1, each labeled with where it
## appears. Makes no plots. Run it last (reads the outputs of 05 and 06).
## Reads about 40 million (cell, LRM) rows of agg_edge.parquet: about 1 minute.

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)}); setDTthreads(6)
D <- block_dir("fig5_aggregation", "data")
PUCK <- "PNX7_F1_Ad"
pct <- function(x, d = 0) sprintf(paste0("%.", d, "f%%"), 100 * x)
cat("\n== Figure 5 and Additional file 1: Figs. S4, S5; Additional file 2: Table S1 ==\n\n")

## ---- A: agreement with CellChat ---------------------------------------------
rho <- as.data.table(read_parquet(file.path(D, "cellchat_perLRM_rho.parquet")))
r <- function(role_) rho[role == role_, sprintf("%.2f (%d LRMs)", median(rho), .N)]
say("Results, Fig. 5 paragraph 1; legend A", "median per-LRM Spearman, senders",   r("sender"))
say("Results, Fig. 5 paragraph 1; legend A", "median per-LRM Spearman, receivers", r("receiver"))
S4 <- c("Il18|Il18rap", "Dll4|Notch3", "Lpl|Lrp2", "Il1b|Il1r1", "Efnb2|Ephb1", "Hgf|Met")
w <- dcast(rho[lrm %in% S4], lrm ~ role, value.var = "rho")[match(S4, lrm)]
say("Fig. S4 legend", "sender / receiver Spearman for the S4 LRMs and Hgf-Met",
    paste(sprintf("%s %.2f/%.2f", sub("\\|", "-", w$lrm), w$sender, w$receiver), collapse = "; "))

## ---- B, S5: send/receive polarity (doublet and low-count types excluded) -----
fam <- fread("fig5_aggregation/supplementary/inputs/TableS1_lrm_families.csv")
cm  <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select = c("cell", "Type.6", "TMA")))
agg <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"), col_select = c("cell", "LRM", "score.out.sum", "score.in.sum")))
setnames(agg, c("score.out.sum", "score.in.sum"), c("o", "i"))
agg <- agg[o > 0 | i > 0]
agg[cm, Type.6 := i.Type.6, on = "cell"]
agg <- agg[!is_excluded(Type.6)]
agg[, pol := o / (o + i)]
agg[fam, family := i.family, on = "LRM"]
say("Results, Fig. 5 paragraph 2; Fig. S5", "cell-LRM pairs that only send or only receive",
    sprintf("%s of %s pairs", pct(mean(agg$pol %in% c(0, 1)), 1), format(nrow(agg), big.mark = ",")))
per <- agg[, .(f = mean(pol %in% c(0, 1))), by = LRM]
say("Fig. S5 legend", "LRMs in panel D", nrow(per))
say("Fig. S5 (A-C) and Hgf-Met", "only send or only receive, per LRM",
    paste(sprintf("%s %s", sub("\\|", "-", c("Il18|Il18rap", "Dll4|Notch3", "Lpl|Lrp2", "Hgf|Met")),
                  sapply(c("Il18|Il18rap", "Dll4|Notch3", "Lpl|Lrp2", "Hgf|Met"), function(l) pct(per[LRM == l, f], 1))), collapse = "; "))
lg <- tstrsplit(per$LRM, "|", fixed = TRUE)
say("Fig. S5 legend", "homophilic LRMs (ligand = receptor gene), all at 0%",
    sprintf("%d (max %s)", sum(lg[[1]] == lg[[2]]), pct(max(per$f[lg[[1]] == lg[[2]]]))))
tm <- agg[, .(m = mean(pol)), by = .(family, Type.6)][, .(lo = min(m), hi = max(m)), by = Type.6]
say("Results, Fig. 5 paragraph 2; Methods", "cell types below 0.45 in one family and above 0.55 in another",
    sprintf("%d of %d", tm[lo < 0.45 & hi > 0.55, .N], nrow(tm)))
at <- agg[Type.6 == "ATII" & !is.na(family), .(m = mean(pol)), by = family][order(-m)]
say("Results, Fig. 5 paragraph 2", "ATII mean polarity, highest and lowest family",
    sprintf("%s %.2f; %s %.2f", at$family[1], at$m[1], at$family[nrow(at)], at$m[nrow(at)]))
cx <- agg[Type.6 == "ATII" & family == "Chemokine", .(s = sum(o)), by = .(ligand = sub("\\|.*", "", LRM))][order(-s)][, p := s / sum(s)]
say("Results, Fig. 5 paragraph 2", "ATII chemokine sending: top ligand and its share of score", sprintf("%s %s", cx$ligand[1], pct(cx$p[1])))
rm(agg); invisible(gc())

## ---- C: edge categories and coverage -----------------------------------------
cats <- c("in", "out", "cross", "self.autocrine", "other.autocrine")
ae <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"),
        col_select = c(paste0("count.", cats), paste0("score.", cats, ".sum"))))
n <- colSums(ae[, paste0("count.", cats), with = FALSE], na.rm = TRUE); n <- n / sum(n)
s <- colSums(ae[, paste0("score.", cats, ".sum"), with = FALSE], na.rm = TRUE); s <- s / sum(s)
rm(ae); invisible(gc())
## Shares expected from geometry alone: every edge of each focal cell's neighborhood in the
## 25 um radius graph of its section (the same dbscan::frNN search NICHESv2 uses), scored or not.
## in + out = 2k, other.autocrine = k, self.autocrine = 1, cross = 2 x neighbor pairs that are
## themselves within 25 um, for a cell with k neighbors.
xy <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select = c("TMA", "x", "y")))
g <- xy[, {
  fr <- dbscan::frNN(cbind(x, y), eps = 25); k <- lengths(fr$id)
  A <- Matrix::sparseMatrix(i = rep(seq_len(.N), k), j = unlist(fr$id), x = 1, dims = c(.N, .N))
  list(k = k, pairs = Matrix::rowSums((A %*% A) * A) / 2)
}, by = TMA]
geo <- c(inout = 2 * sum(g$k), cross = 2 * sum(g$pairs), autocrine = nrow(g) + sum(g$k))
say("Results, Fig. 5 paragraph 3", "neighbors per cell at 25 um (median)", median(g$k))
say("Results, Fig. 5 paragraph 3", "cross-neighborhood share of all neighborhood edges (geometry)",
    pct(geo[["cross"]] / sum(geo)))
rm(xy, g); invisible(gc())
say("Results, Fig. 5 paragraph 3", "cross-neighborhood share of edges / of summed score", sprintf("%s / %s", pct(n[3]), pct(s[3])))
say("Results, Fig. 5 paragraph 3", "incoming + outgoing share of edges / of summed score",
    sprintf("%s / %s", pct(n[1] + n[2]), pct(s[1] + s[2])))
cv <- as.data.table(read_parquet(file.path(D, "coverage.parquet")))
say("Results, Fig. 5 paragraph 3", "median coverage, in+out only -> whole neighborhood",
    sprintf("%s -> %s", pct(median(cv$cov_dir)), pct(median(cv$cov_full))))
mp <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"), col_select = c("cell", "LRM", "score.total.mean")))[LRM == "Hgf|Met"]
tot <- mp[cell %in% cm[TMA == PUCK, cell] & score.total.mean > 0, score.total.mean]
say("Fig. 5 legend C", "map color limits (1st-99th percentile, Hgf-Met, PNX7_F1_Ad)",
    sprintf("%.4f to %.2f", quantile(tot, 0.01), quantile(tot, 0.99)))

## ---- Table S1 -------------------------------------------------------------------
say("Additional file 2: Table S1", "LRMs with a family", nrow(fam))
say("Additional file 2: Table S1", "LRMs per family",
    paste(fam[, .N, by = family][order(-N), sprintf("%s %d", family, N)], collapse = "; "))
cat("\n")

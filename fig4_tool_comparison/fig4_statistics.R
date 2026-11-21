## fig4_tool_comparison/fig4_statistics.R
## Prints every value the manuscript reports for Figure 4 (comparison with
## CytoSignal, COMMOT and Scriabin) and for Additional file 1: Fig. S3, each labeled
## with where it appears. Makes no plots. Run it last (reads the outputs of 05-08).
## Time  : about 5 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(jsonlite)})
D <- block_dir("fig4_tool_comparison", "data")
SECTION <- "PNX7_F1_Ad"; LIG <- "Tgfb1"; REC <- "Tgfbr2"
cat("\n== Figure 4 and Additional file 1: Fig. S3 ==\n\n")

## ---- A: single-cell agreement among the spatial tools ------------------------
ag <- fread(file.path(D, "aligned/aggregate_spearman.csv"))
say("Results, Fig. 4 paragraph 1", "LRM totals, Spearman across LRMs, range over tool pairs",
    sprintf("%.2f to %.2f", min(ag$aggregate_rho), max(ag$aggregate_rho)))
m <- function(a, b) ag[tool1 == a & tool2 == b, sprintf("%.2f (%d LRMs)", percell_median_rho, n_lrm_percell)]
say("Results, Fig. 4 paragraph 1; legend A", "per-cell median, NICHESv2 vs CytoSignal", m("NICHESv2", "CytoSignal"))
say("Results, Fig. 4 paragraph 1; legend A", "per-cell median, NICHESv2 vs COMMOT",     m("NICHESv2", "COMMOT"))
say("Results, Fig. 4 paragraph 1; Fig. S3", "per-cell median, CytoSignal vs COMMOT",   m("CytoSignal", "COMMOT"))

## ---- C: senders of Tgfb1-Tgfbr2 in PNX7_F1_Ad --------------------------------
ed <- as.data.table(read_parquet(file.path(D, "nichesv2", SECTION, "edges.parquet")))[ligand == LIG & receptor == REC]
say("Results, Fig. 4 paragraph 2; legend C", "Tgfb1-Tgfbr2 edges in the section", format(nrow(ed), big.mark = ","))
sh <- ed[, .N, by = sending_type][, p := 100 * N / sum(N)]
say("Results, Fig. 4 paragraph 2", "share sent by transitional + interstitial macrophages",
    sprintf("%.0f%%", sh[sending_type %in% c("Transitional-Macrophage", "Interstitial-Macrophages"), sum(p)]))
## focal receiver = most sender types, ties broken by total score (as in fig4C_sender_edges.py)
fr <- ed[, .(ntype = uniqueN(sending_type), tot = sum(score), n = .N), by = receiving_cell][order(-ntype, -tot)][1]
say("Fig. 4 legend C", "focal receiver: incoming edges, sender types", sprintf("%d edges, %d types", fr$n, fr$ntype))
say("Fig. 4 legend C", "sender types pooled as 'other' (below 1.6%)", sum(sh$p < 1.6))

## ---- D, E: Scriabin on panc8 fluidigmc1 ----------------------------------------
ri <- fromJSON(file.path(D, "scriabin/run_info.json"))
say("Fig. 4 legend D; Methods", "cells in the islet dataset", ri$n_cells)
say("Results, Fig. 4 paragraph 3; legend D", "per-edge Spearman, NICHESv2 vs Scriabin", sprintf("%.3f", ri$overall_spearman))
ct <- as.data.table(read_parquet(file.path(D, "scriabin/celltype_comm.parquet")))
say("Results, Fig. 4 paragraph 3; legend E", "cell-type pair totals, Spearman",
    sprintf("%.2f (%d pairs)", cor(rank(ct$nichesv2), rank(ct$scriabin)), nrow(ct)))
cat("\n")

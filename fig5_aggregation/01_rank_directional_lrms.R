## fig5_aggregation/01_rank_directional_lrms.R
## For each LRM, the cell type that sends most and the one that receives most.
## A cell's outgoing aggregate (score.out.sum) is signal it sends; its incoming
## aggregate (score.in.sum) is signal it receives. Summed by the cell's type, these
## give a sender-type and a receiver-type vector; directionality = 1 - cosine of the
## two. Used to pick the Fig. 5 exemplar (Hgf-Met) and to color the top sender and
## top receiver in Fig. 5B and Fig. S5. Doublet and low-count cells excluded; LRMs
## need >= 200 active cells.
## Input : shared/agg_edge.parquet, cell_meta.parquet, lrm_meta.parquet
## Output: fig5_aggregation/data/lrm_directionality.parquet, lrm_ranking.txt
## Time  : about 2 minutes

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)})
setDTthreads(6)
D <- block_dir("fig5_aggregation", "data")

MIN_CELLS <- 200L   # min active cells (senders or receivers) for a stable rank

## --- load agg (only needed columns) + cell types ---------------------------
agg <- as.data.table(read_parquet(file.path(SHARED, "agg_edge.parquet"),
        col_select = c("cell","LRM","score.out.sum","score.in.sum",
                       "count.out","count.in")))
cm  <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"),
        col_select = c("cell","Type.6")))
lrm <- as.data.table(read_parquet(file.path(SHARED, "lrm_meta.parquet")))

agg[cm, Type.6 := i.Type.6, on = "cell"]
## exclude expert-doublet / QC focal cells from the type vectors
agg <- agg[!grepl("Doublet|LowCount|Low-Count|Low.Count", Type.6)]

## --- sender-type and receiver-type vectors per LRM -------------------------
send.dt <- agg[score.out.sum > 0, .(out = sum(score.out.sum)), by = .(LRM, Type.6)]
recv.dt <- agg[score.in.sum  > 0, .(inn = sum(score.in.sum )), by = .(LRM, Type.6)]
vec <- merge(send.dt, recv.dt, by = c("LRM","Type.6"), all = TRUE)
vec[is.na(out), out := 0]; vec[is.na(inn), inn := 0]

cosdiff <- function(a, b) {
  n <- sqrt(sum(a^2)) * sqrt(sum(b^2))
  if (n == 0) return(NA_real_)
  1 - sum(a * b) / n
}
dir.dt <- vec[, .(directionality = cosdiff(out, inn),
                  top_sender   = Type.6[which.max(out)],
                  top_receiver = Type.6[which.max(inn)]),
              by = LRM]

## --- activity + polarity summaries per LRM ---------------------------------
act <- agg[, .(n_send_cells = sum(score.out.sum > 0),
               n_recv_cells = sum(score.in.sum  > 0),
               out_sum_tot  = sum(score.out.sum),
               in_sum_tot   = sum(score.in.sum)), by = LRM]
act[, n_active := pmax(n_send_cells, n_recv_cells)]

rank.dt <- merge(dir.dt, act, by = "LRM")
rank.dt <- merge(rank.dt, lrm[, .(LRM, ligand, receptor)], by = "LRM", all.x = TRUE)

## chemokine flag (ligand/receptor family)
chemo_rx <- "^(Cxcl|Ccl|Cx3cl|Xcl|Cxcr|Ccr|Cx3cr|Xcr)"
rank.dt[, is_chemokine := grepl(chemo_rx, ligand) | grepl(chemo_rx, receptor)]
## Cxcl1 double-count caveat (known non-unique LRMs)
rank.dt[, cxcl1_dup := LRM %in% c("Cxcl1|Cxcr1","Cxcl1|Cxcr2")]

rank.dt <- rank.dt[n_active >= MIN_CELLS]
setorder(rank.dt, -directionality)
rank.dt[, rank := .I]

write_parquet(rank.dt, file.path(D, "lrm_directionality.parquet"))

sink(file.path(D, "lrm_ranking.txt"), split = TRUE)
cat("== 01_rank_directional_lrms ==\n", format(Sys.time()), "\n")
cat(sprintf("LRMs passing MIN_CELLS=%d: %d\n\n", MIN_CELLS, nrow(rank.dt)))
cat("=== TOP 25 by directionality (1 - cosine of sender vs receiver type vectors) ===\n")
print(rank.dt[1:25, .(rank, LRM, directionality = round(directionality,3),
                      top_sender, top_receiver, n_send_cells, n_recv_cells,
                      chemo = is_chemokine, dup = cxcl1_dup)])
cat("\n=== TOP 15 CHEMOKINE LRMs by directionality ===\n")
print(rank.dt[is_chemokine == TRUE][1:15,
      .(rank, LRM, directionality = round(directionality,3),
        top_sender, top_receiver, n_send_cells, n_recv_cells, dup = cxcl1_dup)])
cat("\ndone\n")
sink()

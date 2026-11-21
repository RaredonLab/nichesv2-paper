## fig3_scoring/01_extract_scores.R
## Reads the four NICHESv2 objects once each and saves the small tables the rest
## of Fig. 3 and Figs. S1, S2 use, so no later script reloads an object.
##
##   1. A fixed random sample of 150,000 edges (set.seed(1), drawn from the edge
##      list of the first object), and each sampled edge's score per LRM under
##      every setting. Used by Fig. 3D, 3E(iii), Fig. S2 and the agreement numbers.
##   2. The total and mean score of every LRM under every setting (Fig. 3D left).
##   3. The exemplar screen for Fig. 3C: within section PNX7_F1_Ad, the number of
##      edges of each LRM and the Spearman correlation of its raw x product and
##      norm x product scores.
##   4. Every edge sent by the two cell types of Fig. 3E(i, ii), with its
##      raw x product and norm x product score and each LRM's median score over
##      all its edges in the atlas.
##
## Input : shared/NICHESv2_PPLR_rad25_<setting>.rds (4), shared/cell_meta.parquet
## Output: fig3_scoring/data/
##           sample_edges.rds, score_<setting>.parquet (4), edge_list.parquet,
##           lrm_agg_all.csv, lrm_total_wide.csv,
##           exemplar_screen_PNX7F1Ad.csv, panelE_sender_edges.parquet
## Time  : about 15 minutes (each object takes 3-5 minutes to load)
##
## Note: the per-LRM totals in step 2 count the exact-duplicate rows of two Cxcl1
## LRMs twice (the shipped ConnectomeDB2025 rat table lists them twice). This
## shifts nothing in Fig. 3D, which ranks totals. Scripts that use the sampled
## scores drop those duplicates with unique().

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)})
setDTthreads(6)
OUT <- block_dir("fig3_scoring", "data")

SECTION <- "PNX7_F1_Ad"                                           # Fig. 3A, 3C
SENDERS <- c("Activated-Mesothelium", "Transitional-Macrophage")  # Fig. 3E(i, ii)

cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select = c("cell", "TMA", "Type.6")))
section.cells <- cm[TMA == SECTION, cell]
send.cells    <- cm[Type.6 %in% SENDERS, cell]
typ <- setNames(cm$Type.6, cm$cell)

sample.edges <- NULL
lrm_list <- list(); screen <- list(); sender <- list()
for (s in SETTINGS) {
  obj <- readRDS(nichesv2_rds(s)); tick(sprintf("%s loaded", s))
  ed  <- obj$edge.data

  ## 1. fixed edge sample and its scores
  if (is.null(sample.edges)) {
    set.seed(1)
    sample.edges <- sample(obj$edge.list$edge, min(150000L, nrow(obj$edge.list)))
    saveRDS(sample.edges, file.path(OUT, "sample_edges.rds"))
    write_parquet(obj$edge.list, file.path(OUT, "edge_list.parquet"))
  }
  sub <- ed[.(sample.edges), on = "edge", nomatch = NULL][, .(edge, LRM, score)]
  setnames(sub, "score", s)
  write_parquet(sub, file.path(OUT, paste0("score_", s, ".parquet")))

  ## 2. per-LRM totals
  lrm_list[[s]] <- ed[, .(total = sum(score), mean = mean(score), n_edges = .N), by = LRM][, setting := s]

  if (s %in% c("raw_product", "norm_product")) {
    tag <- sub("_product", "", s)
    ## 3. exemplar screen: edges with both cells in the section
    el.sec <- obj$edge.list[SendingCell %in% section.cells & ReceivingCell %in% section.cells, edge]
    x <- ed[.(el.sec), on = "edge", nomatch = NULL, .(edge, LRM, score)]
    setnames(x, "score", tag)
    screen[[tag]] <- x
    ## 4. sender edges, with each LRM's atlas-wide median score
    el.snd <- obj$edge.list[SendingCell %in% send.cells]
    lrm.ref <- ed[, .(mx = max(score), md = median(score)), by = LRM]
    y <- ed[.(el.snd$edge), on = "edge", nomatch = NULL][, .(edge, LRM, score)]
    y <- merge(y, lrm.ref, by = "LRM")
    setnames(y, c("score", "mx", "md"), paste0(tag, c("", "_max", "_med")))
    sender[[tag]] <- list(sub = y, el = el.snd)
  }
  rm(obj, ed, sub); invisible(gc())
}

lrm_long <- rbindlist(lrm_list)
fwrite(lrm_long, file.path(OUT, "lrm_agg_all.csv"))
fwrite(dcast(lrm_long, LRM ~ setting, value.var = "total"), file.path(OUT, "lrm_total_wide.csv"))

ex <- merge(screen$raw, screen$norm, by = c("edge", "LRM"))
ex <- ex[, .(n_edges = .N, cor_raw_norm = cor(raw, norm, method = "spearman")), by = LRM]
setorder(ex, cor_raw_norm)
fwrite(ex, file.path(OUT, "exemplar_screen_PNX7F1Ad.csv"))

pe <- merge(sender$raw$sub, sender$norm$sub, by = c("edge", "LRM"))
pe <- merge(pe, sender$raw$el[, .(edge, SendingCell, ReceivingCell)], by = "edge")
pe[, `:=`(s.type = typ[SendingCell], r.type = typ[ReceivingCell])]
pe <- pe[!is.na(s.type) & !is.na(r.type), .(LRM, s.type, r.type, raw, raw_med, norm, norm_med)]
write_parquet(pe, file.path(OUT, "panelE_sender_edges.parquet"))

tick(sprintf("done: %d LRMs, %s sampled edges, %d LRMs screened in %s, %s sender edges",
             uniqueN(lrm_long$LRM), format(length(sample.edges), big.mark = ","), nrow(ex), SECTION,
             format(nrow(pe), big.mark = ",")))

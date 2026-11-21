## fig5_aggregation/04_concordance_spatial.R
## Joins NICHESv2 and spatial CellChat per LRM and sender-receiver cell-type pair:
## NICHESv2 = number of edges and mean raw and normalized edge score; CellChat =
## communication probability summed over sections. Doublet and low-count types
## excluded. The report gives the sum-based agreement as a check.
## Input : shared/edges_raw_product.parquet; fig5_aggregation/data/cellchat_spatial_communication.parquet
## Output: fig5_aggregation/data/concordance_spatial.parquet, concordance_spatial_report.txt
## Time  : about 2 minutes

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)}); setDTthreads(6)
D <- block_dir("fig5_aggregation", "data")
EDGES <- edges_parquet("raw_product")
excl <- function(v) grepl("Doublet|LowCount|Low.Count", v)

## NICHESv2 type->type (mean edge score) + marginals
ed <- open_dataset(EDGES)
n2 <- ed |> dplyr::filter(!is.na(score)) |> dplyr::group_by(lrm, sending_type, receiving_type) |>
  dplyr::summarise(n_edges=dplyr::n(), n2_score=mean(score), n2_norm=mean(score_norm), .groups="drop") |>
  dplyr::collect() |> as.data.table()
n2 <- n2[!excl(sending_type) & !excl(receiving_type)]

## SPATIAL CellChat: aggregate prob across pucks
cc <- as.data.table(read_parquet(file.path(D,"cellchat_spatial_communication.parquet")))
cc[, lrm := paste(ligand, receptor, sep="|")]
cc <- cc[!excl(source) & !excl(target)]
ccp <- cc[, .(cc_prob=sum(prob)), by=.(lrm, source, target)]

m <- merge(n2, ccp, by.x=c("lrm","sending_type","receiving_type"),
           by.y=c("lrm","source","target"), all=TRUE)
write_parquet(m, file.path(D,"concordance_spatial.parquet"))
mm <- m[!is.na(n2_norm) & !is.na(cc_prob) & cc_prob>0]

sink(file.path(D,"concordance_spatial_report.txt"), split=TRUE)
cat("== 04_concordance_spatial ==\n", format(Sys.time()), "\n")
cat(sprintf("matched type-pairs (both>0): %d\n", nrow(mm)))
cat("\n-- per type-pair (pooled Spearman) --\n")
cat(sprintf("  raw score : %.3f | norm : %.3f\n",
    cor(mm$cc_prob,mm$n2_score,method="spearman"), cor(mm$cc_prob,mm$n2_norm,method="spearman")))
for (thr in c(30,100,300)) { s<-mm[n_edges>=thr]
  cat(sprintf("  n_edges>=%-4d raw=%.3f norm=%.3f (n=%d)\n", thr,
      cor(s$cc_prob,s$n2_score,method="spearman"), cor(s$cc_prob,s$n2_norm,method="spearman"), nrow(s))) }

## marginal sender / receiver agreement
snd <- ed |> dplyr::filter(!is.na(score)) |> dplyr::group_by(lrm, sending_type) |>
  dplyr::summarise(n2_out=sum(score), .groups="drop") |> dplyr::collect() |> as.data.table()
rcv <- ed |> dplyr::filter(!is.na(score)) |> dplyr::group_by(lrm, receiving_type) |>
  dplyr::summarise(n2_in=sum(score), .groups="drop") |> dplyr::collect() |> as.data.table()
setnames(snd,"sending_type","type"); setnames(rcv,"receiving_type","type")
cco <- cc[,.(cc_out=sum(prob)),by=.(lrm,source)]; setnames(cco,"source","type")
cci <- cc[,.(cc_in =sum(prob)),by=.(lrm,target)]; setnames(cci,"target","type")
mo <- merge(snd[!excl(type)], cco[!excl(type)], by=c("lrm","type"))
mi <- merge(rcv[!excl(type)], cci[!excl(type)], by=c("lrm","type"))
perL <- function(dt,a,b) { r <- dt[, .(rho=if(.N>=5) suppressWarnings(as.numeric(cor(get(a),get(b),method="spearman"))) else NA_real_), by=lrm]; r[is.finite(rho)] }
po<-perL(mo,"n2_out","cc_out"); pii<-perL(mi,"n2_in","cc_in")
cat(sprintf("\n-- marginal agreement --\n  SENDER per-LRM median rho=%.3f (n=%d) pooled=%.3f\n",
    median(po$rho), nrow(po), cor(mo$n2_out,mo$cc_out,method="spearman")))
cat(sprintf("  RECEIVER per-LRM median rho=%.3f (n=%d) pooled=%.3f\n",
    median(pii$rho), nrow(pii), cor(mi$n2_in,mi$cc_in,method="spearman")))
tsa<-merge(mo[order(-n2_out),.SD[1],by=lrm][,.(lrm,a=type)],mo[order(-cc_out),.SD[1],by=lrm][,.(lrm,b=type)],by="lrm")
tra<-merge(mi[order(-n2_in ),.SD[1],by=lrm][,.(lrm,a=type)],mi[order(-cc_in ),.SD[1],by=lrm][,.(lrm,b=type)],by="lrm")
cat(sprintf("  TOP-SENDER match=%.2f (n=%d) | TOP-RECEIVER match=%.2f (n=%d)\n",
    mean(tsa$a==tsa$b),nrow(tsa), mean(tra$a==tra$b),nrow(tra)))
cat("\ndone\n"); sink()

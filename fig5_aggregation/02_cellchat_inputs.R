## fig5_aggregation/02_cellchat_inputs.R
## The expression matrices and cell labels CellChat needs, from the raw x product
## NICHESv2 object (its cell.data holds every cell's raw and normalized expression
## of the 480 genes, so CellChat and NICHESv2 see the same data).
## Input : shared/NICHESv2_PPLR_rad25_raw_product.rds
## Output: fig5_aggregation/data/expr_for_cellchat.rds
##           $data genes x cells (normalized), $counts genes x cells (raw),
##           $meta data.frame(cell, Type.6, x, y, TMA)
## Time  : about 5 minutes

source("config/paths.R")
suppressMessages({library(NICHESv2); library(data.table); library(Matrix)})
obj.path <- nichesv2_rds("raw_product")
D <- block_dir("fig5_aggregation", "data")

t0 <- Sys.time(); message("loading object ...")
obj <- readRDS(obj.path)
message(sprintf("loaded in %.1f min", as.numeric(difftime(Sys.time(), t0, units="mins"))))

cd <- as.data.table(obj$cell.data)          # cell, gene, score, score.norm
genes <- sort(unique(cd$gene))
cells <- obj$cell.list
gi <- match(cd$gene, genes); ci <- match(cd$cell, cells)

mk <- function(x) sparseMatrix(i=gi, j=ci, x=x, dims=c(length(genes),length(cells)),
                               dimnames=list(genes, cells))
data.mat   <- mk(cd$score.norm)
counts.mat <- mk(cd$score)

cm <- as.data.table(obj$cell.meta)
meta <- as.data.frame(cm[match(cells, cell), .(cell, Type.6, x, y, TMA)])
rownames(meta) <- meta$cell

saveRDS(list(data=data.mat, counts=counts.mat, meta=meta),
        file.path(D,"expr_for_cellchat.rds"), compress="xz")
message(sprintf("done: %d genes x %d cells cached", length(genes), length(cells)))

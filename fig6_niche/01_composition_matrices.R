## fig6_niche/01_composition_matrices.R
## Neighborhood-composition matrices (focal cell type x neighbor cell type), one per
## timepoint (Day 0, 3, 7, 14): the mean fraction of each neighbor type among the
## radius-25 neighbors of cells of each focal type. Cell types kept: >= 50 cells
## overall and present at every timepoint; doublet and low-count types dropped.
## Rows and columns share one order, from ward.D2 clustering of the pooled matrix.
## Fig. 6A takes its Day 7 - Day 0 difference from here.
## Input : shared/cell_meta.parquet, nbr_composition.parquet
## Output: fig6_niche/data/composition_matrices.rds
##           $mats (4 matrices, aligned to $ord), $ord, $types, $marg (per-timepoint
##           neighbor fractions over all cells)
## Time  : about 5 seconds

source("config/paths.R")
suppressMessages({library(data.table); library(arrow)}); setDTthreads(6)
source("fig6_niche/_style.R")
D <- block_dir("fig6_niche", "data")

sc <- arrow::schema(arrow::open_dataset(file.path(SHARED, "nbr_composition.parquet")))
propcols <- grep("neighbor\\.prop$", names(sc), value=TRUE)
nbname   <- gsub("\\.","-", sub("\\.neighbor\\.prop$","", propcols))
keep     <- !is_excluded(nbname)                 # drop Doublet / Low-Count columns
propcols <- propcols[keep]; nbname <- nbname[keep]

cm <- as.data.table(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select=c("cell","Type.6","Timepoint")))
cm <- cm[Timepoint %in% c("Day 0","Day 3","Day 7","Day 14") & !is_excluded(Type.6)]
comp <- as.data.table(read_parquet(file.path(SHARED, "nbr_composition.parquet"), col_select=c("cell",propcols)))
comp <- comp[cm, on="cell", nomatch=0]
comp[, Timepoint := factor(Timepoint, levels=c("Day 0","Day 3","Day 7","Day 14"))]
setnames(comp, propcols, nbname)

## common cell-type set on both axes: >=50 cells overall AND present at every
## timepoint (>=1) so no all-NA rows / grey stripes in the maps.
ct.tp <- dcast(comp[, .N, by=.(Type.6,Timepoint)], Type.6~Timepoint, value.var="N", fill=0)
present.all <- ct.tp[ct.tp[, do.call(pmin, .SD)>=1, .SDcols=levels(comp$Timepoint)], Type.6]
focal.types <- comp[, .N, by=Type.6][N>=50, Type.6]
types <- intersect(intersect(sort(unique(focal.types)), present.all), nbname)

## pooled matrix -> fixed clustered order (same order on both axes)
pooled <- comp[Type.6 %in% types, lapply(.SD, mean), by=Type.6, .SDcols=types]
Mp <- as.matrix(pooled[, ..types]); rownames(Mp) <- pooled$Type.6
ord <- rownames(Mp)[hclust(dist(Mp), method="ward.D2")$order]

## per-timepoint focal x neighbour mean matrices, aligned to the full ord x ord
## grid (missing focal rows -> NA) so all timepoints are conformable.
tp.mat <- function(tp) {
  m <- comp[Type.6 %in% types & Timepoint==tp, lapply(.SD, mean), by=Type.6, .SDcols=types]
  M <- as.matrix(m[, ..types]); rownames(M) <- m$Type.6
  full <- matrix(NA_real_, length(ord), length(ord), dimnames=list(ord, ord))
  full[rownames(M), colnames(M)] <- M
  full
}
mats <- setNames(lapply(levels(comp$Timepoint), tp.mat), levels(comp$Timepoint))

## tissue-wide neighbour marginals per timepoint = the EXPECTED fraction each
## neighbour type would occupy if cells mixed at random (used by s06).
marg <- setNames(lapply(levels(comp$Timepoint),
                        function(tp) colMeans(as.matrix(comp[Timepoint==tp, ..types]), na.rm=TRUE)),
                 levels(comp$Timepoint))

saveRDS(list(mats=mats, ord=ord, types=types, marg=marg),
        file.path(D,"composition_matrices.rds"))

cat(sprintf("cell types kept: %d | matrices: %d x %d x %d timepoints\n",
            length(types), nrow(mats[[1]]), ncol(mats[[1]]), length(mats)))
message("done")

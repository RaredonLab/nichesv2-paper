## fig4_tool_comparison/08_scriabin_celltypes.R
## NICHESv2 vs Scriabin per cell-type pair, on the same islet data and LR pairs as
## 07: total signal from each sending cell type to each receiving cell type, for
## both tools (Fig. 4E). Each tool is run as in 07.
## Input : panc8 (SeuratData)
## Output: fig4_tool_comparison/data/scriabin/celltype_comm.parquet
##           (stype, rtype, nichesv2, scriabin)
## Time  : about 8 minutes

source("config/paths.R")
suppressMessages({
  library(Seurat); library(SeuratData); library(NICHESv2)
  library(data.table); library(arrow); library(ggplot2); library(patchwork)
})
source("fig4_tool_comparison/_scriabin_core.R"); load_scriabin_core()

## -- data + LR set (same as 08) ----------------------------------------------
panc8 <- LoadData("panc8")
fl <- subset(panc8, cells = colnames(panc8)[panc8$tech == "fluidigmc1"])
fl <- NormalizeData(fl, verbose = FALSE)
fl <- SCTransform(fl, verbose = FALSE)
DefaultAssay(fl) <- "RNA"
expr <- GetAssayData(fl, assay = "RNA", layer = "data")
genes <- rownames(fl)
ctype <- setNames(as.character(fl$celltype), colnames(fl))
meta <- data.frame(cell = colnames(fl), celltype = ctype, stringsAsFactors = FALSE)
rownames(meta) <- meta$cell

lrdb <- load_LRM_database("connectomedb2025", species = "human", verbose = FALSE)
lr <- lrdb[!grepl("_", lrdb$ligand) & !grepl("_", lrdb$receptor), c("ligand", "receptor")]
lr <- unique(lr[lr$ligand %in% genes & lr$receptor %in% genes, ])

## -- NICHESv2 (non-spatial) -> cell-type communication -----------------------
niches <- create_NICHESObject(count.mtx = expr, meta.data = meta, LRM.db = lr,
                              mode = "nonspatial", species = "human",
                              cell.type.col = "celltype", method = "product",
                              verbose = FALSE)
ed <- as.data.table(niches$edge.data)
el <- as.data.table(niches$edge.list)
ed[el, on = "edge", `:=`(from = i.SendingCell, to = i.ReceivingCell)]
ed[, `:=`(stype = ctype[from], rtype = ctype[to])]
nv.ct <- ed[, .(nichesv2 = sum(score)), by = .(stype, rtype)]
nv.lrm <- ed[, .(score = sum(score)), by = LRM][order(-score)][1:20]

## -- Scriabin (native SCT CCIM) -> cell-type communication -------------------
ccim <- GenerateCCIM(fl, assay = "SCT", slot = "data",
                     database = "custom", ligands = lr$ligand, recepts = lr$receptor)
S <- GetAssayData(ccim, assay = "CCIM", layer = "counts")
cp <- tstrsplit(colnames(S), "=", fixed = TRUE)
sc.ct <- data.table(stype = ctype[cp[[1]]], rtype = ctype[cp[[2]]],
                    scriabin = Matrix::colSums(S))[, .(scriabin = sum(scriabin)),
                                                    by = .(stype, rtype)]

## -- merge, concordance of the cell-type matrices ----------------------------
m <- merge(nv.ct, sc.ct, by = c("stype", "rtype"), all = TRUE)
m[is.na(m)] <- 0
rho.ct <- cor(rank(m$nichesv2), rank(m$scriabin))
write_parquet(m, file.path(block_dir("fig4_tool_comparison", "data", "scriabin"), "celltype_comm.parquet"))
cat(sprintf("Cell-type communication concordance (Spearman): %.3f over %d type-pairs\n",
            rho.ct, nrow(m)))


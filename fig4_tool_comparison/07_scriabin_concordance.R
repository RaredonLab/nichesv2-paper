## fig4_tool_comparison/07_scriabin_concordance.R
## NICHESv2 vs Scriabin per edge, on non-spatial data: the Fluidigm C1 subset
## (638 cells, 13 cell types) of the human pancreatic islet data of Lawlor et al.
## 2017 (GEO GSE86469), from the R package panc8.SeuratData (v3.0.2). This is
## Scriabin's own tutorial dataset. Fig. 4D.
##
## Each tool is run as its authors intend: NICHESv2 on log-normalized counts, in
## non-spatial mode (cell pairs sampled within each pair of cell types, seed 42);
## Scriabin on SCTransform-normalized expression, all cell pairs. Every
## NICHESv2-sampled pair is present in Scriabin's matrix, so edges are matched on
## the NICHESv2 pairs. LR pairs: single-gene ConnectomeDB2025 (human) pairs whose
## genes are both measured, the same set for both tools.
## Input : panc8 (SeuratData)
## Output: fig4_tool_comparison/data/scriabin/concordance_edges.parquet
##           (from, to, ligand, receptor, LRM, nichesv2, scriabin), run_info.json
## Time  : about 8 minutes (SCTransform and Scriabin's dense all-pairs matrix,
##         about 10 GB of memory)

source("config/paths.R")
suppressMessages({
  library(Seurat); library(SeuratData); library(NICHESv2)
  library(data.table); library(arrow); library(jsonlite); library(ggplot2)
})
source("fig4_tool_comparison/_scriabin_core.R"); load_scriabin_core()

OUT.D <- block_dir("fig4_tool_comparison", "data", "scriabin")

## -- 1. panc8 fluidigmc1, log-normalised -------------------------------------
panc8 <- LoadData("panc8")
fl <- subset(panc8, cells = colnames(panc8)[panc8$tech == "fluidigmc1"])
fl <- NormalizeData(fl, verbose = FALSE)                      # NICHESv2 native: lognorm
fl <- SCTransform(fl, verbose = FALSE)                        # Scriabin native: SCT
DefaultAssay(fl) <- "RNA"
expr <- GetAssayData(fl, assay = "RNA", layer = "data")      # lognorm, genes x cells
genes <- rownames(fl)
meta <- data.frame(cell = colnames(fl), celltype = as.character(fl$celltype),
                   stringsAsFactors = FALSE)
rownames(meta) <- meta$cell            # create_NICHESObject matches cells by rowname

## -- 2. harmonised single-gene LR set (shared by both tools) ------------------
lrdb <- load_LRM_database("connectomedb2025", species = "human", verbose = FALSE)
lr <- lrdb[!grepl("_", lrdb$ligand) & !grepl("_", lrdb$receptor), c("ligand", "receptor")]
lr <- unique(lr[lr$ligand %in% genes & lr$receptor %in% genes, ])
cat("cells:", ncol(fl), "| LR pairs:", nrow(lr), "\n")

## -- 3. NICHESv2 (non-spatial mode, main entry point) ------------------------
niches <- create_NICHESObject(count.mtx = expr, meta.data = meta, LRM.db = lr,
                              mode = "nonspatial", species = "human",
                              cell.type.col = "celltype", method = "product",
                              verbose = FALSE)
ne <- as.data.table(niches$edge.data)          # edge | LRM | score | score.norm
el <- as.data.table(niches$edge.list)          # edge | SendingCell | ReceivingCell
ne[el, on = "edge", `:=`(from = i.SendingCell, to = i.ReceivingCell)]
ne[, c("ligand", "receptor") := tstrsplit(LRM, "|", fixed = TRUE)]
ne <- ne[score > 0]
cat("NICHESv2 non-autocrine sampled edges scored:", nrow(ne), "\n")

## -- 4. Scriabin CCIM (all-by-all, same LR set, its native SCT expression) ----
ccim <- GenerateCCIM(fl, assay = "SCT", slot = "data",
                     database = "custom", ligands = lr$ligand, recepts = lr$receptor)
S <- GetAssayData(ccim, assay = "CCIM", layer = "counts")   # rows "lig=rec", cols "send=recv"

## -- 5. look up Scriabin score for each NICHESv2 edge -------------------------
row.key <- paste(ne$ligand, ne$receptor, sep = "=")
col.key <- paste(ne$from, ne$to, sep = "=")
ri <- match(row.key, rownames(S)); ci <- match(col.key, colnames(S))
ok <- !is.na(ri) & !is.na(ci)
ne <- ne[ok]; ri <- ri[ok]; ci <- ci[ok]
ne[, scriabin := S[cbind(ri, ci)]]
setnames(ne, "score", "nichesv2")
res <- ne[, .(from, to, ligand, receptor, LRM, nichesv2, scriabin)]
write_parquet(res, file.path(OUT.D, "concordance_edges.parquet"))

## -- 6. concordance metrics --------------------------------------------------
overall <- cor(rank(res$nichesv2), rank(res$scriabin))
per <- res[, .(rho = if (.N >= 30) cor(rank(nichesv2), rank(scriabin)) else NA_real_,
               n = .N), by = LRM][!is.na(rho)]
cat(sprintf("Overall per-edge Spearman: %.4f  (n=%d edges)\n", overall, nrow(res)))
cat(sprintf("Per-LRM Spearman: median %.4f over %d LRMs\n", median(per$rho), nrow(per)))

write_json(list(section = "panc8_fluidigmc1", n_cells = ncol(fl),
                n_lr = nrow(lr), n_edges = nrow(res),
                overall_spearman = round(overall, 4),
                perLRM_median_spearman = round(median(per$rho), 4)),
           file.path(OUT.D, "run_info.json"), auto_unbox = TRUE, pretty = TRUE)


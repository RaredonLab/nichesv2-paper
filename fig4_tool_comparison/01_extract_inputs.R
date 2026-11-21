## fig4_tool_comparison/01_extract_inputs.R
## Writes the inputs that CytoSignal, COMMOT and the NICHESv2 extraction all read,
## so every spatial tool sees the same counts, coordinates, cell types and LR pairs.
## Fig. 4A-C use one section, PNX7_F1_Ad (23,024 cells).
##
## LR pairs: the ligand-receptor pairs NICHESv2 scored, taken from
## shared/edges_raw_product.parquet. The unique (ligand, receptor) rows of that file
## are 558 pairs plus one empty pair (NA, NA), which comes from the placeholder rows
## for edges with no score. The empty pair is kept so the files match those the
## figure was made from; COMMOT drops it (558 pairs) and it gets no score elsewhere.
##
## Input : the GEO object; shared/edges_raw_product.parquet
## Output: fig4_tool_comparison/data/inputs/<section>/
##           counts.mtx (genes x cells, raw counts), genes.tsv, barcodes.tsv,
##           meta.csv (cell, x, y, celltype, nCount), lr_pairs.csv, manifest.json
## Usage : Rscript fig4_tool_comparison/01_extract_inputs.R            (PNX7_F1_Ad)
##         Rscript fig4_tool_comparison/01_extract_inputs.R all        (all 24 sections)
## Time  : about 3 minutes

source("config/paths.R")
suppressMessages({library(Seurat); library(Matrix); library(arrow); library(jsonlite)})

SECTION <- "PNX7_F1_Ad"
args <- commandArgs(TRUE)
sections <- if (length(args) == 0) SECTION else args[1]

lr.pairs <- read_parquet(edges_parquet("raw_product"), col_select = c("ligand", "receptor"))
lr.pairs <- unique(as.data.frame(lr.pairs))
lr.pairs <- lr.pairs[order(lr.pairs$ligand, lr.pairs$receptor), ]
tick(sprintf("%d unique ligand-receptor rows (including the empty pair)", nrow(lr.pairs)))

obj <- load_pplr(); tick("GEO object loaded")
DefaultAssay(obj) <- "Xenium"          # the gene assay (the object's default assay is not genes)
if (identical(sections, "all")) sections <- sort(unique(as.character(obj$TMA)))

for (sec in sections) {
  out.dir <- block_dir("fig4_tool_comparison", "data", "inputs", sec)
  keep <- rownames(obj@meta.data)[obj@meta.data$TMA == sec]
  counts <- as(GetAssayData(obj, assay = "Xenium", layer = "counts")[, keep], "CsparseMatrix")
  md <- obj@meta.data[keep, c("x", "y", "Type.6", "nCount_Xenium")]
  meta <- data.frame(cell = keep, x = md$x, y = md$y, celltype = as.character(md$Type.6),
                     nCount = md$nCount_Xenium, stringsAsFactors = FALSE)
  stopifnot(identical(meta$cell, colnames(counts)))

  Matrix::writeMM(counts, file.path(out.dir, "counts.mtx"))
  writeLines(rownames(counts), file.path(out.dir, "genes.tsv"))
  writeLines(colnames(counts), file.path(out.dir, "barcodes.tsv"))
  write.csv(meta, file.path(out.dir, "meta.csv"), row.names = FALSE)
  write.csv(lr.pairs, file.path(out.dir, "lr_pairs.csv"), row.names = FALSE)
  write_json(list(section = sec, n_cells = ncol(counts), n_genes = nrow(counts),
                  n_lr_pairs = nrow(lr.pairs), n_celltypes = length(unique(meta$celltype)),
                  counts_orientation = "genes x cells (transpose for AnnData: cells x genes)",
                  coord_units = "microns", radius_um = 25, assay = "Xenium",
                  counts_layer = "counts", celltype_col = "Type.6"),
             file.path(out.dir, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  tick(sprintf("%s: %d cells", sec, length(keep)))
}

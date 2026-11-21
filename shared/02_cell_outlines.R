## shared/02_cell_outlines.R
## Segmented cell outlines as an sf polygon table, used for the cell maps in
## Fig. 5C and Fig. 6D. One row per cell: cell name, all metadata columns, the
## 480 Xenium gene counts, and the outline polygon.
## Input : the GEO object (config/paths.R), which holds the outlines of all 24
##         sections as Seurat FOV images
## Output: shared/pplr.plotting.Robj  (object `pplr.plotting`)
## Time  : about 2 minutes
##
## Based on PPLR_polygonObjectGeneration_2026-02-04.R. Changes: the object is
## loaded here, outlines are matched to cells by name rather than by row order,
## and the result is saved.

source("config/paths.R")
suppressMessages({library(Seurat); library(sf); library(data.table)})

obj <- load_pplr(); tick("GEO object loaded")

## Outline vertices of every cell in the 24 sections ("fov" is the whole-slide image)
fovs <- setdiff(names(obj@images), "fov")
seg <- rbindlist(lapply(fovs, function(im) {
  d <- as.data.table(GetTissueCoordinates(obj, image = im)); d[, fov := im]; d
}))
tick(sprintf("%s outline vertices from %d sections", format(nrow(seg), big.mark = ","), length(fovs)))

## Swap x and y so that maps drawn in R have the usual orientation
setnames(seg, c("x", "y"), c("y", "x"))
setkey(seg, cell)                          # stable: keeps vertex order within a cell

## One closed polygon per cell, cells in name order
cells <- sort(unique(seg$cell), method = "radix")
idx   <- split(seq_len(nrow(seg)), factor(seg$cell, levels = cells))
xy    <- as.matrix(seg[, .(x, y)])
polys <- lapply(idx, function(i) {
  m <- xy[i, , drop = FALSE]
  if (any(m[1, ] != m[nrow(m), ])) m <- rbind(m, m[1, ])
  st_polygon(list(m))
})
tick("polygons built")

## Attach metadata and gene counts by cell name
meta   <- data.frame(cell = colnames(obj), obj@meta.data, check.names = FALSE, row.names = NULL)
counts <- as.data.frame(t(as.matrix(LayerData(obj, assay = "Xenium", layer = "counts"))), check.names = FALSE)
counts$cell <- rownames(counts)
tab <- merge(merge(data.frame(cell = cells), meta, by = "cell", sort = FALSE), counts, by = "cell", sort = FALSE)
tab <- tab[match(cells, tab$cell), ]
rownames(tab) <- NULL

pplr.plotting <- st_sf(tab, geometry = st_sfc(polys))
save(pplr.plotting, file = file.path(SHARED, "pplr.plotting.Robj"))
tick(sprintf("wrote pplr.plotting.Robj (%d cells)", nrow(pplr.plotting)))

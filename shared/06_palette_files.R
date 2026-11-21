## shared/06_palette_files.R
## Writes the cell-type palette as plain hex codes:
##   shared/celltype_colors.csv                  all 79 types (celltype, hex), read by the Python scripts
##   shared/TissuePlex_palette_celltype_Type6.csv the 59 types present in the atlas (category, color),
##                                                loaded into TissuePlex for the hand-made renders
## Input : shared/palette_celltype.R, shared/cell_meta.parquet
## Time  : seconds

source("config/paths.R")
source("shared/palette_celltype.R")
suppressMessages(library(arrow))

hex <- vapply(cell.type.colors, function(col) {
  m <- grDevices::col2rgb(col); sprintf("#%02X%02X%02X", m[1], m[2], m[3]) }, "")
write.csv(data.frame(celltype = names(hex), hex = unname(hex)),
          file.path(SHARED, "celltype_colors.csv"), row.names = FALSE)
present <- unique(read_parquet(file.path(SHARED, "cell_meta.parquet"), col_select = "Type.6")$Type.6)
tp <- hex[names(hex) %in% present]
write.csv(data.frame(category = names(tp), color = unname(tp)),
          file.path(SHARED, "TissuePlex_palette_celltype_Type6.csv"), row.names = FALSE, quote = FALSE)
tick(sprintf("wrote palettes: %d types, %d present in the atlas", length(hex), length(tp)))

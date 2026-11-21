## fig5_aggregation/supplementary/TableS1_lrm_families.R
## Additional file 2: Table S1. The family assignment of the 558 LRMs scored in the
## PPLR atlas. Each LRM was assigned by hand to one of seven families by the
## molecular family of its ligand (curated table in supplementary/inputs/); these
## families are the columns of Fig. 5B (bottom).
## Rows are grouped by family in the order of Fig. 5B's legend and keep the curated
## order within each family; LRMs are written ligand-receptor.
## Input : fig5_aggregation/supplementary/inputs/TableS1_lrm_families.csv
## Output: fig5_aggregation/supplementary/TableS1/Additional_file_2_TableS1.xlsx
##         (sheet "Table S1" and a README sheet)
## Time  : seconds

source("config/paths.R")
suppressMessages({library(data.table); library(openxlsx)})

fam <- fread("fig5_aggregation/supplementary/inputs/TableS1_lrm_families.csv")
stopifnot(nrow(fam) == 558, !anyDuplicated(fam$LRM))
LABEL <- c(Chemokine = "Chemokine", Cytokine = "Cytokine", GrowthFactor = "Growth factor",
           Wnt_Hh = "Wnt/Hedgehog", Contact_Guidance = "Contact/guidance",
           Adhesion_ECM = "Adhesion/ECM", Other = "Other")
stopifnot(all(fam$family %in% names(LABEL)))
fam[, ord := match(family, names(LABEL))]
tab <- fam[order(ord, seq_len(.N)), .(LRM = gsub("|", "-", LRM, fixed = TRUE),
                                       Ligand = ligand, Receptor = receptor, Family = LABEL[family])]

wb <- createWorkbook()
addWorksheet(wb, "Table S1")
writeData(wb, "Table S1", tab, headerStyle = createStyle(textDecoration = "bold"))
setColWidths(wb, "Table S1", cols = 1:4, widths = c(22, 14, 14, 18))
freezePane(wb, "Table S1", firstRow = TRUE)
addWorksheet(wb, "README")
writeData(wb, "README", colNames = FALSE, x = c(
  "Supplementary Table S1. Family assignment of the 558 LRMs scored in the PPLR atlas.",
  "Each LRM was assigned to one of seven families by the molecular family of its ligand. These families are the columns of Fig. 5B (bottom).",
  "Columns: LRM, ligand-receptor mechanism; Ligand, ligand gene; Receptor, receptor gene; Family, assigned family."))
out <- file.path(block_dir("fig5_aggregation", "supplementary", "TableS1"), "Additional_file_2_TableS1.xlsx")
saveWorkbook(wb, out, overwrite = TRUE)
print(tab[, .N, by = Family])
message("wrote ", out)

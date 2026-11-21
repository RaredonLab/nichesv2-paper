## shared/palette_celltype.R
## The one cell-type color palette used in every figure (Type.6 names; supplied by
## the PPLR study). Source it to get `cell.type.colors`; run
## shared/06_palette_files.R to write the CSV versions for Python and TissuePlex.

cell.type.colors <- c(
  "aCap"="magenta","Activated-Alveolar-Macrophages"="#D81159","Activated-Fibroblasts"="tomato",
  "Activated-Mesothelium"="deeppink","Adventitial-Fibroblasts"="royalblue","Airway-SMCs"="plum4",
  "Alveolar-Fibroblasts"="lightgoldenrod","Alveolar-Macrophages"="#01BAEF","Alveolar-Pericytes"="lawngreen",
  "Arterial-Endothelium"="red4","Arterial-SMCs"="forestgreen","ATI"="firebrick","ATII"="steelblue",
  "B-Cells"="#f9a3ef","Basal"="white","BASC"="yellow","Basophils"="#1167dd","Bronchial-Endothelium"="yellow2",
  "Bronchial-Pericytes"="dimgray","Ciliated"="purple","Cycling-Endothelium"="plum1","Cycling-Epithelium"="#61C9AF",
  "Cycling-Lymphoid"="sienna","Cycling-Mesenchyme"="#f0d442","Cycling-Myeloid"="#40376E","Dendritic-Cells"="#ad8674",
  "Dendritic-Cells-Type-1"="saddlebrown","Dendritic-Cells-Type-2"="orchid4","EMT-Like"="salmon",
  "Endo-ATI-Doublet"="palevioletred","Endo-ATII-Doublet"="lightblue4","Endo-B-Doublet"="lightgreen",
  "Endo-MacAlv-Doublet"="pink2","Endo-MacInt-Doublet"="slateblue","Endo-NK-Doublet"="lightyellow",
  "Endo-Pericyte-Doublet"="orange4","Endo-T-Doublet"="green4","Follicular-B-Cells"="#f8b5b5","gCap"="orange",
  "Imm-Epi-Doublet"="#d0ff00","Interstitial-Macrophages"="#FFF000","Low-Count"="grey40","LowCount-Endo"="grey50",
  "LowCount-Epi"="grey75","Lymphatic-Endothelium"="#00A9A5","Lymphoid-Interferon-Induced"="#F8F4A6",
  "Mast-Cells"="#AFFC41","Mesothelium"="paleturquoise1","Monocytes"="ivory","Monocytes-Classical"="purple4",
  "Monocytes-Non-classical"="mediumvioletred","Myeloid-Dendritic-Cells"="#ABA00F","Myofibroblasts"="#00A9CF",
  "Natural-Killer-Cells"="#E0CA3C","Neuroendocrine"="navyblue","Neuron-1"="#AB3428","Neuron-2"="#610345",
  "Neutrophils"="seagreen","Parenchymal-B-Cells"="pink3","Peribronchial-Fibroblasts"="#cbc2fa",
  "Pericytes"="olivedrab2","Perivenous-Lymphatic-Endothelium"="cyan3","Plasma-Cells"="#989FCE",
  "Plasmacytoid-Dendritic-Cells"="#ffe5ec","Regulatory-T-Cells"="#347FC4","Regulatory-T-Cells-Cd8"="#151dc1",
  "Schwann-Cells"="#EEFF00","Secretory"="skyblue","T-Cells"="#4900FF","T-Cells-Rag1"="#8734F0",
  "Transitional-Epithelium"="springgreen","Transitional-Fibroblasts"="#b01FFA","Transitional-Macrophage"="#1fffff",
  "Tuft"="violetred","Type-1-Innate-Lymphoid-Cells"="#fe5b91","Type-2-Innate-Lymphoid-Cells"="#FF000D",
  "Vascular-SMCs"="#c0c0bc","Venous-Endothelium"="blue","Venous-SMCs"="#a5f7c0")

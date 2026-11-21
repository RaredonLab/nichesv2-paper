# TissuePlex views for Fig. 3A, 3C and Fig. S1A

All renders show section **PNX7_F1_Ad** and were made by hand in TissuePlex from the
edge files written by `shared/04_export_tissueplex.R`. Signal is the edge score in
viridis (yellow = high). The gray background graph is drawn at about 20% opacity and
is not signal. The color maximum is the score at which the color scale tops out.

| Panel | LRM | Edge file | Color maximum | Render (original file name) |
|---|---|---|---|---|
| 3A | Tgfb1-Tgfbr1 | `edges_raw_product.parquet` | 6 | `Tgfb1-Tgfbr1_raw_product_max6.png` |
| 3A | Tgfb1-Tgfbr1 | `edges_raw_minimum.parquet` | 3 | `Tgfb1-Tgfbr1_raw_minimum_max3.png` |
| 3A | Tgfb1-Tgfbr1 | `edges_norm_product.parquet` | 40 | `Tgfb1-Tgfbr1_norm_product_max40.png` |
| 3A | Tgfb1-Tgfbr1 | `edges_norm_minimum.parquet` | 7 | `Tgfb1-Tgfbr1_norm_minimum_max7.png` |
| 3A, zoom | Tgfb1-Tgfbr1 | `edges_raw_product.parquet` | 8 | `Tgfb1-Tgfbr1_raw_product_crop_max8.png` |
| 3A, zoom | Tgfb1-Tgfbr1 | `edges_norm_product.parquet` | 40 | `Tgfb1-Tgfbr1_norm_product_crop_max40.png` |
| 3C | Tgfb1-Tgfbr2 | `edges_raw_product.parquet` | 8 | `Tgfb1-Tgfbr2_raw_product_max8.png` |
| 3C | Tgfb1-Tgfbr2 | `edges_norm_product.parquet` | 30 | `Tgfb1-Tgfbr2_norm_product_max30.png` |
| 3C | Hgf-Cd44 | `edges_raw_product.parquet` | 5 | `Hgf-Cd44_raw_product_max5.png` |
| 3C | Hgf-Cd44 | `edges_norm_product.parquet` | 40 | `Hgf-Cd44_norm_product_max40.png` |
| S1A | none (cell types only) | any | none | `supplementary/inputs/FigS1A_celltype_map_TissuePlex.png` |

Fig. S1A colors cells by type, with transitional macrophages (#1FFFFF) and ATII
(#4682B4) highlighted and every other cell type gray. The text-free viridis color
bars used to annotate these panels in Illustrator are not scripted.

The Fig. 3C exemplars (Tgfb1-Tgfbr2 and Hgf-Cd44) were chosen from the screen in
`data/exemplar_screen_PNX7F1Ad.csv`. Among the LRMs with at least 20,000 edges in this
section, they were among those whose raw and normalized scores agreed least.

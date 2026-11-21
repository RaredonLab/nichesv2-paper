# fig5_aggregation: Figure 5, Additional file 1 (Figs. S4, S5) and Additional file 2 (Table S1)

Figure 5 shows that NICHESv2 agrees with CellChat at the cell-type level, then goes past
it: sending and receiving are resolved per cell, and the whole neighborhood of a cell is
aggregated. The exemplar LRM is Hgf-Met, and the map section is PNX7_F1_Ad. Every script
reads the neighborhood aggregation saved by `shared/05_aggregation_cache.R`. Run `shared/`
first. Then, from the repository root:

| Order | Script | Makes | Time |
|---|---|---|---|
| 1 | `01_rank_directional_lrms.R` | top sending and receiving cell type per LRM | 2 min |
| 1 | `02_cellchat_inputs.R` | expression matrices for CellChat | 5 min |
| 1 | `06_compute_coverage.R` | per-LRM coverage, in + out vs whole neighborhood | 10 s |
| 2 | `03_run_cellchat_spatial.R` | spatial CellChat on all 24 sections | 25 min |
| 3 | `04_concordance_spatial.R` | NICHESv2 and CellChat joined per LRM and cell-type pair | 2 min |
| 4 | `05_concordance_cmean.R` | per-LRM agreement with CellChat (Fig. 5A, S4) | 30 s |
| 5 | `fig5A_cellchat_concordance.R` | Fig. 5A | 10 s |
| 5 | `fig5B_send_receive.R` | Fig. 5B | 45 s |
| 5 | `fig5C_maps.R` | Fig. 5C maps and color bar | 20 s |
| 5 | `fig5C_quant.R` | Fig. 5C edge categories and coverage | 5 s |
| 5 | `supplementary/FigS4_cellchat_more_LRMs.R` | Fig. S4 | 30 s |
| 5 | `supplementary/FigS5_send_receive.R` | Fig. S5 | 30 s |
| any | `supplementary/TableS1_lrm_families.R` | Additional file 2 (Table S1) | seconds |
| 6 | `fig5_statistics.R` | prints every value reported for Fig. 5, S4, S5 and Table S1 | 1 min |

Scripts with the same order number can run in any order. `_style.R`, `_crop_square.py`
and `supplementary/FigS4_crop_common.py` are helpers. Outputs go to
`<DATA_DIR>/fig5_aggregation/`. `panels/` holds the panels as placed in the figure, with
titles and axis titles added in Illustrator.

**LRM families.** `supplementary/inputs/TableS1_lrm_families.csv` assigns each of the 558
LRMs to one family by the molecular family of its ligand. It was curated by hand, so it
is an input, not an output. It feeds Fig. 5B (bottom) and Table S1.

**Versions.** CellChat 2.2.0.9001, Seurat 5.2.1, igraph 2.1.4, sf 1.0.20, openxlsx 4.2.8.
The circle plots are cropped with Python (Pillow 11.3.0).

## Reproducibility

Rerun on 20 November 2026 and compared with the files the submitted figure was made
from: every panel of Fig. 5, Figs. S4 and S5 were byte-identical, Table S1 had identical
cell values, and every reported value was unchanged. Two intermediate tables
(`concordance_spatial`, `cellchat_marginals`) differ by floating-point rounding only
(relative difference below 4e-15), and the correlations built from them are identical.

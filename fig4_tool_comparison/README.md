# fig4_tool_comparison: Figure 4 and Additional file 1, Fig. S3

Figure 4 compares NICHESv2 with three tools that score cell pairs: CytoSignal and COMMOT
(spatial, on section PNX7_F1_Ad of the PPLR atlas) and Scriabin (non-spatial, on the
Fluidigm C1 islet data of Lawlor et al. 2017, GEO GSE86469, via `panc8.SeuratData`).
Run `shared/` first. Then, from the repository root:

| Order | Script | Makes | Time |
|---|---|---|---|
| 1 | `01_extract_inputs.R` | `data/inputs/PNX7_F1_Ad/`: counts, coordinates, cell types and LR pairs every spatial tool reads | 3 min |
| 2 | `02_run_cytosignal.R` | CytoSignal receiver scores | 15 s |
| 2 | `03_run_commot.py` | COMMOT receiver and sender scores | 50 min |
| 2 | `05_extract_nichesv2.R` | NICHESv2 receiver scores and edges for the section | 10 s |
| 3 | `04_commot_vectorfield.py` | COMMOT vector field for Tgfb1-Tgfbr2 | 1 min |
| 3 | `06_concordance_per_lrm.py` | agreement among the three spatial tools | 15 s |
| 1 | `07_scriabin_concordance.R` | NICHESv2 vs Scriabin per edge | 8 min |
| 1 | `08_scriabin_celltypes.R` | NICHESv2 vs Scriabin per cell-type pair | 8 min |
| any | `09_commot_pair_check.py` | two toy-data checks behind the COMMOT statements in Results, Table 1 and Discussion (`checks/`) | seconds |
| 4 | `fig4A_concordance_histograms.py` | Fig. 4A | seconds |
| 4 | `fig4B_insitu.py` | Fig. 4B | seconds |
| 4 | `fig4C_sender_edges.py` | Fig. 4C | seconds |
| 4 | `fig4DE_scriabin.R` | Fig. 4D, E | 20 s |
| 4 | `supplementary/FigS3_concordance_all_pairs.py` | Fig. S3 | seconds |
| 5 | `fig4_statistics.R` | prints every value reported for Fig. 4 and S3 | seconds |

Scripts with the same order number can run in any order. `07` and `08` do not use the
PPLR data and can run at any time. `_concordance_common.py` and `_scriabin_core.R` are
helpers. Outputs go to `<DATA_DIR>/fig4_tool_comparison/`: `panels/` holds the plots as
placed in the figure (titles and axis titles were added in Illustrator).

## Tools and versions

All three spatial tools get the same counts, cell coordinates, cell types and LR pairs,
and a 25 µm neighborhood. See each script's header for its settings.

| Tool | Version | Notes |
|---|---|---|
| CytoSignal | 0.5.1 (`remotes::install_github("welch-lab/cytosignal")`) | needs a Fortran runtime; on macOS run with `DYLD_FALLBACK_LIBRARY_PATH` pointing at gfortran's lib folder |
| COMMOT | 0.0.3 (`pip install commot`), with numpy 1.26.4, scanpy 1.10.3, anndata 0.10.8 | needs numpy < 2 |
| Scriabin | GitHub BlishLab/scriabin, commit `bce695b` | not installed: `_scriabin_core.R` fetches the source once and loads `GenerateCCIM()` from it |
| Seurat / SeuratData | 5.2.1 / 0.2.2.9002, `panc8.SeuratData` 3.0.2 | islet data |

## Reproducibility

Rerun on 20 November 2026 and compared with the files the submitted figure was made
from: inputs, CytoSignal, the COMMOT vector field, NICHESv2 and Scriabin outputs, all
panels except Fig. 4C, and Fig. S3 were byte-identical, and every reported value was
unchanged. COMMOT receiver scores differ between runs by up to 1e-14 (floating-point
order), which moves three per-LRM correlations by at most 4e-6. Fig. 4C has the same
content; the order of edges with tied scores, and with it the spider legend order,
followed an unordered file read in the original run and is fixed now.

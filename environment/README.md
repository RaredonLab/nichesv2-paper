# Software environment

Versions used for the rerun of 20–21 November 2026, on an Apple-silicon Mac (macOS 14,
64 GB RAM). Fig. 2 was run on an HPC node with other versions; see
`fig2_efficiency/hpc/README.md`.

## R 4.3.3

| Package | Version | Used by |
|---|---|---|
| NICHESv2 | 1.0.0 | `shared/`, Fig. 4 (Scriabin comparison) |
| Seurat / SeuratObject | 5.2.1 / 5.0.2 | `shared/`, Fig. 4 |
| data.table | 1.17.0 | all |
| arrow | 19.0.1 | all |
| Matrix | 1.6.5 | all |
| ggplot2 / patchwork / scales / cowplot | 3.5.2 / 1.3.0 / 1.4.0 / 1.2.0 | all panels |
| sf | 1.0.20 | `shared/`, Figs. 5, 6 maps |
| hexbin, svglite, ggrepel, png | 1.28.5, 2.2.1, 0.9.6, 0.1.8 | Figs. 3, S1 |
| CellChat | 2.2.0.9001 | Fig. 5, S4 |
| igraph | 2.1.4 | Fig. 5A, S4 circle plots |
| cytosignal | 0.5.1 | Fig. 4 |
| SeuratData / panc8.SeuratData | 0.2.2.9002 / 3.0.2 | Fig. 4D, E |
| dplyr, pbapply, tibble, jsonlite | 1.2.1, 1.7.2, 3.2.1, 1.9.1 | Fig. 4 |
| openxlsx | 4.2.8 | Table S1 |
| viridisLite | 0.4.2 | Fig. 6 keys |

## Python 3.9.23

| Package | Version | Used by |
|---|---|---|
| commot | 0.0.3 | Fig. 4 |
| numpy | 1.26.4 | Fig. 4 (COMMOT needs numpy < 2) |
| scipy, pandas, anndata, scanpy | 1.13.1, 2.2.2, 0.10.8, 1.10.3 | Fig. 4 |
| matplotlib, pyarrow | 3.9.4, 16.1.0 | Fig. 4 panels |
| Pillow | 11.3.0 | Fig. 5A, S4 (cropping) |

## Install notes

- **NICHESv2 1.0.0** from <https://github.com/RaredonLab/NICHESv2>.
- **Memory.** `shared/03_run_nichesv2.R` peaks near 35 GB and
  `shared/04_export_tissueplex.R` near 50 GB. R on macOS caps vector memory, so raise
  the cap with `R_MAX_VSIZE=100Gb` in `~/.Renviron`. A value already set there
  overrides one given on the command line.
- **CytoSignal** (`remotes::install_github("welch-lab/cytosignal")`) compiles Fortran. On
  macOS without a system gfortran, install it with conda
  (`conda install -c conda-forge gfortran`), point `FC`, `F77` and `FLIBS` in
  `~/.R/Makevars` at the conda folder, and run CytoSignal scripts with
  `DYLD_FALLBACK_LIBRARY_PATH=<conda>/lib`.
- **COMMOT** (`pip install commot`) uses `np.Inf`, which numpy 2 removed. Keep
  numpy < 2.
- **Scriabin** is not installed. `fig4_tool_comparison/_scriabin_core.R` fetches its
  source at a fixed commit and loads `GenerateCCIM()` from it.
- **Locale.** `shared/04_export_tissueplex.R` sorts LRM names in the en_US locale, so
  the `lrm_id` numbering matches the submitted files.

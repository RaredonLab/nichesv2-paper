# fig2_efficiency/hpc: the benchmark as run

These files are the Fig. 2 benchmark exactly as it ran on the Yale McCleary HPC on
2 July 2026: a single node (Intel Xeon Platinum 8358, 2 x 32 cores, about 1 TB RAM) with
16 cores allocated through SLURM. They are kept unchanged as a record. Rerunning needs a
similar machine: NICHESv1 used up to 707 GB at the largest size, and the full run took
about 2.2 hours.

| File | What it is |
|---|---|
| `benchmark_NICHESv2_vs_NICHESv1.R` | the benchmark: 24 square crops per size (half-width 100-600 µm around each section's centroid, 5,065 to 158,690 cells), NICHESv2 `create_NICHESObject()` with n.cores 1, 2, 4 and NICHESv1 `RunNICHES()` (CellToCellSpatial only), both spatial, radius 25 µm, FANTOM5 rat LR pairs; runtime from `proc.time()`, peak memory from `gc()` |
| `benchmark_helpers.R` | cropping, timing and labeling helpers it sources |
| `benchmark_results.csv` | its output, read by `../fig2ABCD_efficiency.R` and `../fig2_statistics.R` |
| `Get_thisSession_Info.R`, `hpc_session_info_20260702_154609.txt` | the session record |

Versions: R 4.4.1, NICHESv2 0.0.9000, NICHES 1.2.4 (NICHESv1), Seurat 5.1.0.

To rerun, edit two lines at the top of the benchmark script: `setwd()` and `SEURAT_PATH`.
The script reads the object saved as `PPLR.polished.with.territory.and.neighborhood.2025-11-17.Robj`,
which is the GEO object `xenium.PPLR.20260728.Robj` under its earlier name (the data are
identical; only the stored object name differs). With the GEO file, also change
`env[["PPLR.polished"]]` to the name the file loads, or use `load_pplr()` from
`config/paths.R`.

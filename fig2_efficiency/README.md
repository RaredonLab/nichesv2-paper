# fig2_efficiency: Figure 2

Figure 2 compares the speed and memory of NICHESv2 with NICHESv1 on crops of the PPLR atlas
of increasing size. The benchmark needed an HPC node (up to 707 GB of memory), so it is not
rerun here. Its scripts, session record and results table are in `hpc/` (see
`hpc/README.md`). The figure and every reported value come from the results table:

| Script | Makes | Time |
|---|---|---|
| `fig2ABCD_efficiency.R` | Fig. 2A-D (`panels/Figure2_panels_ABCD.png`, `.pdf`) | seconds |
| `fig2_statistics.R` | prints every value reported for Fig. 2 | seconds |

Neither script needs `shared/`. The benchmark used NICHESv2 0.0.9000, the version current
in July 2026. Every other figure uses 1.0.0.

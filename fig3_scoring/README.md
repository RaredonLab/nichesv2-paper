# fig3_scoring: Figure 3 and Additional file 1, Figs. S1 and S2

Figure 3 compares NICHESv2's four scoring settings (raw or normalized input, product
or minimum). Run `shared/` first. Then, from the repository root:

| Order | Script | Makes | Time |
|---|---|---|---|
| 1 | `01_extract_scores.R` | `data/`: the fixed 150,000-edge sample and its scores, LRM totals, the Fig. 3C exemplar screen, the Fig. 3E(i, ii) sender edges | 15 min |
| 2 | `02_setting_agreement.R` | `tables/concordance_*.csv` (agreement values in Results and Methods) | 1 min |
| 3 | `fig3B_scoring_schematic.R` | Fig. 3B cells and color key | seconds |
| 3 | `fig3D_agreement_grid.R` | Fig. 3D | 3 min |
| 3 | `fig3E_i_ii_sender_violins.R` | Fig. 3E(i), 3E(ii) | 1 min |
| 3 | `fig3E_iii_calibration.R` | Fig. 3E(iii) | 3 min |
| 3 | `supplementary/FigS1_regions_transcript_count.R` | Fig. S1A–C | 1 min |
| 3 | `supplementary/FigS2_step1_depth_variance.R` | tables for Fig. S2B | 2 min |
| 4 | `supplementary/FigS2_step2_within_celltype_pair.R` | tables for Fig. S2C, D | 2 min |
| 5 | `supplementary/FigS2_step3_panels.R` | Fig. S2A–D | 2 min |
| 6 | `fig3_statistics.R` | prints every value reported for Fig. 3, S1, S2 | seconds |

Fig. 3E(i), (ii) and (iii) in the script names are the left, middle and right plots of
panel E, which the manuscript calls Fig. 3E, left, middle and right.

Scripts with the same order number can run in any order. Outputs go to
`<DATA_DIR>/fig3_scoring/`: `panels/` holds the panels as placed in the figure (no
titles or axis titles, which were added in Illustrator), and `panels_annotated/` holds
the same panels with titles and axis titles.

## Made by hand

- **Fig. 3A, 3C and Fig. S1A** are TissuePlex renders of section PNX7_F1_Ad. Their
  settings are in `tissueplex_views.md`. The edges come from `shared/edges_*.parquet`.
  The Fig. S1A render is kept in `supplementary/inputs/` because the Fig. S1 script
  reads it.
- **Fig. 3B**: the score table was built in Illustrator.
- All panels were assembled in Illustrator.

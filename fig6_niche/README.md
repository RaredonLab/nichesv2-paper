# fig6_niche: Figure 6

Figure 6 uses neighborhood composition to compare the lung at Regeneration (Day 7) with
Homeostasis (Day 0), and follows the transitional niche. Run `shared/` first. Then, from
the repository root:

| Order | Script | Makes | Time |
|---|---|---|---|
| 1 | `01_composition_matrices.R` | per-timepoint neighborhood-composition matrices | 5 s |
| 2 | `fig6ABD_composition.R` | Fig. 6A, 6B, 6D | 15 s |
| any | `fig6CD_keys.R` | keys for Fig. 6C and 6D | seconds |
| 3 | `fig6_statistics.R` | prints every value reported for Fig. 6 | seconds |

`_style.R` is a helper. Outputs go to `<DATA_DIR>/fig6_niche/`. `panels/` holds the
panels as placed in the figure, with titles and axis titles added in Illustrator.

## Made by hand

The two Fig. 6C close-ups (Tnc-Itgb6, Day 0 and Day 7) are TissuePlex renders. Their
sections, frames and display settings are in `tissueplex_views.md`.

## Reproducibility

Rerun on 21 November 2026 and compared with the files the submitted figure was made
from. The composition matrices were identical and every PNG panel and key was
byte-identical. The PDF keys differed only in their creation dates, and every reported
value was unchanged.

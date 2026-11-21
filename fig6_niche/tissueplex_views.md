# TissuePlex views for Fig. 6C

Fig. 6C shows Tnc-Itgb6 edges with cell outlines and transcripts in two close-ups, made
by hand in TissuePlex (version 1.0.1) and exported on 19 November 2026. The edge files
are written by `shared/04_export_tissueplex.R`.

| Panel | Timepoint | Section | Frame (µm, Xenium coordinates) |
|---|---|---|---|
| 6C, left | Day 0 (Homeostasis) | PNX0_F1_Ad | x 1549–1799, y 4607–4857 |
| 6C, right | Day 7 (Regeneration) | PNX7_F1_Ad | x 1828–2078, y 13562–13812 |

TissuePlex shows Xenium coordinates as (x, -y).

Display settings shared by both close-ups:

- **Edges.** LRM Tnc-Itgb6, colored by edge score in viridis on a fixed 0–6 scale (key:
  `fig6C_edge_colourbar`).
- **Cells.** The transitional trio is colored and every other cell type is gray (#6E6E6E):
  Transitional-Epithelium #00FF7F, Transitional-Fibroblasts #B01FFA,
  Transitional-Macrophage #1FFFFF. TissuePlex draws cells semi-transparent on black,
  so the keys use colors sampled from the exports.
- **Transcripts.** Tnc #E1BDED (pink), Itgb6 #EB461A (red).

In Figure 6, the Day-0 image was enlarged until its 20 µm scale bar matched that of the
Day-7 image, and both were cropped to the same width.

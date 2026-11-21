#!/usr/bin/env python3
"""fig4_tool_comparison/fig4A_concordance_histograms.py

Fig. 4A: per-LRM Spearman correlation of per-cell receiver scores, NICHESv2 vs
CytoSignal and NICHESv2 vs COMMOT, as two histograms with one set of bins and axis
limits; dashed line = median. No titles or axis titles (added in Illustrator).
The control pair, CytoSignal vs COMMOT, is in Fig. S3.
Input : fig4_tool_comparison/data/aligned/perlrm_spearman_*.csv (from 06)
Output: fig4_tool_comparison/panels/panelA_NICHESv2_vs_{CytoSignal,COMMOT}.png (600 dpi)
Time  : about 1 second
"""
import os, sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir, SHARED
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAB = block_dir("fig4_tool_comparison", "data", "aligned")
OUT = block_dir("fig4_tool_comparison", "panels")

# publication rc: embedded/editable fonts, clean sans-serif, despined
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11,
    "xtick.labelsize": 10, "ytick.labelsize": 10,
    "axes.linewidth": 0.9, "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
MEDLINE = "#222222"

# (tool1, tool2, colour) -- colour follows the non-NICHESv2 tool
PAIRS = [("NICHESv2", "CytoSignal", "#4C9BD4"),
         ("NICHESv2", "COMMOT",     "#E08214")]

RHO = {(t1, t2): pd.read_csv(
           os.path.join(TAB, f"perlrm_spearman_{t1}_vs_{t2}.csv"))["rho"].values
       for t1, t2, _ in PAIRS}

# shared bins (same edges) + shared axis limits so the two panels are comparable
allr = np.concatenate(list(RHO.values()))
edge = 0.02
BINS = np.linspace(np.floor(allr.min() / edge) * edge, np.ceil(allr.max() / edge) * edge, 34)
YMAX = max(np.histogram(r, bins=BINS)[0].max() for r in RHO.values())
XLIM = (BINS[0] - 0.01, BINS[-1] + 0.01)
YLIM = (0, YMAX * 1.06)


def panel(t1, t2, colour):
    rho = RHO[(t1, t2)]; med = float(np.median(rho))
    fig, ax = plt.subplots(figsize=(5.8, 3.4))   # match the original Fig 4 draft aspect
    ax.hist(rho, bins=BINS, color=colour, edgecolor="white", linewidth=0.5, alpha=0.95)
    ax.axvline(med, color=MEDLINE, lw=1.4, ls="--")
    ax.set_xlim(*XLIM); ax.set_ylim(*YLIM)
    ax.set_xlabel("Per-LRM Spearman ρ  (across cells)")
    ax.set_ylabel("Number of LRMs")
    ax.tick_params(length=3.5)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"panelA_{t1}_vs_{t2}.png"), dpi=600)
    plt.close(fig)
    print(f"{t1} vs {t2}: median rho {med:.3f}, n={len(rho)} "
          f"(shared x {XLIM[0]:.2f}..{XLIM[1]:.2f}, y max {YLIM[1]:.0f})")


for t1, t2, colour in PAIRS:
    panel(t1, t2, colour)

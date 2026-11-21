#!/usr/bin/env python3
"""fig4_tool_comparison/supplementary/FigS3_concordance_all_pairs.py

Additional file 1: Fig. S3. Single-cell agreement for all three pairs of spatial
tools, including the control pair CytoSignal vs COMMOT (no NICHESv2), which shows
whether NICHESv2 is the outlier. Histogram = per-LRM, per-cell Spearman correlation;
each panel is annotated with its median and with the per-LRM (section total)
correlation. Titles and axis labels are included (not assembled in Illustrator).
Input : fig4_tool_comparison/data/aligned/ (from 06)
Output: fig4_tool_comparison/supplementary/FigS3/FigS3_concordance_all_pairs.png (600 dpi)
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
OUT = block_dir("fig4_tool_comparison", "supplementary", "FigS3")

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11,
    "xtick.labelsize": 10, "ytick.labelsize": 10,
    "axes.linewidth": 0.9, "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
})
MEDLINE = "#222222"

# Three bright, mutually distinct hues. The first two are the established tool
# colours (CytoSignal blue, COMMOT orange) so this figure reads against Panel A;
# the control takes Okabe-Ito bluish green, already used elsewhere in the paper
# (Figs 2 and 5). Blue / orange / green is a standard colourblind-safe triple.
PAIRS = [("NICHESv2", "CytoSignal", "#4C9BD4"),
         ("NICHESv2", "COMMOT",     "#E08214"),
         ("CytoSignal", "COMMOT",   "#009E73")]

RHO = {(t1, t2): pd.read_csv(
           os.path.join(TAB, f"perlrm_spearman_{t1}_vs_{t2}.csv"))["rho"].values
       for t1, t2, _ in PAIRS}
AGG = pd.read_csv(os.path.join(TAB, "aggregate_spearman.csv"))

# one set of bins and one set of limits across all three, so they are comparable
allr = np.concatenate(list(RHO.values()))
edge = 0.02
BINS = np.linspace(np.floor(allr.min() / edge) * edge,
                   np.ceil(allr.max() / edge) * edge, 34)
YMAX = max(np.histogram(r, bins=BINS)[0].max() for r in RHO.values())

fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.6), sharex=True, sharey=True)
for ax, (t1, t2, colour) in zip(axes, PAIRS):
    rho = RHO[(t1, t2)]; med = float(np.median(rho))
    agg = float(AGG.query("tool1 == @t1 and tool2 == @t2").aggregate_rho.iloc[0])

    ax.hist(rho, bins=BINS, color=colour, edgecolor="white", linewidth=0.5, alpha=0.95)
    ax.axvline(med, color=MEDLINE, lw=1.4, ls="--")
    ax.set_xlim(BINS[0] - 0.01, BINS[-1] + 0.01)
    ax.set_ylim(0, YMAX * 1.06)
    ax.set_title(f"{t1} vs {t2}", fontweight="bold")
    ax.set_xlabel("Per-LRM Spearman ρ  (across cells)")
    ax.tick_params(length=3.5)
    ax.text(0.03, 0.95,
            f"per-cell median ρ = {med:.2f}\ninteraction-level ρ = {agg:.2f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=9.5)
axes[0].set_ylabel("Number of LRMs")

fig.tight_layout()
out = os.path.join(OUT, "FigS3_concordance_all_pairs.png")
fig.savefig(out, dpi=600)
print("wrote", out)
for t1, t2, _ in PAIRS:
    print(f"  {t1:>10} vs {t2:<11} median {np.median(RHO[(t1,t2)]):.3f}")

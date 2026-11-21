#!/usr/bin/env python3
"""fig4_tool_comparison/fig4C_sender_edges.py

Fig. 4C: what NICHESv2 keeps, for Tgfb1-Tgfbr2 in section PNX7_F1_Ad, as three plots:
  panelC_edgemap  every edge, colored by the sender's cell type
  panelC_bar      share of edges by sender cell type (types below 1.6% pooled as "other")
  panelC_spider   one receiver's incoming edges: the receiver with the most sender
                  types (ties broken by total score), in a 76 x 76 um window, with
                  the single value CytoSignal and COMMOT give that cell
Cell-type colors from shared/celltype_colors.csv.
Input : fig4_tool_comparison/data/nichesv2/<section>/edges.parquet,
        data/{cytosignal,commot}/<section>/receiver_scores.parquet, data/inputs/<section>/meta.csv
Output: fig4_tool_comparison/panels/panelC_{edgemap,bar,spider}.png (600 dpi)
Time  : about 3 seconds
"""
import os, sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir, SHARED
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

D = block_dir("fig4_tool_comparison", "data")
OUT = block_dir("fig4_tool_comparison", "panels")
SECTION, LIG, REC = "PNX7_F1_Ad", "Tgfb1", "Tgfbr2"
BAR_THRESH = 1.6

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
})

meta = pd.read_csv(os.path.join(D, "inputs", SECTION, "meta.csv")).set_index("cell")
_ctc = pd.read_csv(os.path.join(SHARED, "celltype_colors.csv"))
CT = dict(zip(_ctc.celltype, _ctc.hex))
def ctcol(t): return CT.get(t, "#BBBBBB")

ed = pd.read_parquet(os.path.join(D, "nichesv2", SECTION, "edges.parquet"))
ed = ed[(ed.ligand == LIG) & (ed.receptor == REC)].copy()
cs = pd.read_parquet(os.path.join(D, "cytosignal", SECTION, "receiver_scores.parquet"))
cm = pd.read_parquet(os.path.join(D, "commot", SECTION, "receiver_scores.parquet"))


def save(fig, name, tight=True):
    kw = {"bbox_inches": "tight", "pad_inches": 0.01} if tight else {}
    fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=600, **kw)
    plt.close(fig)


# ---- C1: per-sender edge map (ALL cells, natural aspect, minimal margin) ----
fig, a = plt.subplots(figsize=(6.0, 6.2))
x, y = meta.x.values, meta.y.values
a.scatter(x, y, c="0.9", s=2, linewidths=0, rasterized=True)
es = ed.sort_values("score")
segs = np.stack([es[["x1", "y1"]].values, es[["x2", "y2"]].values], axis=1)
a.add_collection(LineCollection(segs, colors=[ctcol(s) for s in es.sending_type],
                                linewidths=0.4, alpha=0.7))
a.set_aspect("equal"); a.invert_yaxis(); a.autoscale()
a.margins(0); a.axis("off")           # keep every cell; only remove the padding
save(fig, "panelC_edgemap")

# ---- C2: sender-type composition bar (a little shorter) ----
fig, a = plt.subplots(figsize=(5.6, 5.5))
pct = ed.sending_type.value_counts(normalize=True).mul(100)
keep = pct[pct >= BAR_THRESH].sort_values()
other = float(pct[pct < BAR_THRESH].sum()); n_other = int((pct < BAR_THRESH).sum())
labels = list(keep.index); vals = list(keep.values); cols = [ctcol(t) for t in labels]
if other > 0:
    labels = [f"other ({n_other} types)"] + labels; vals = [other] + vals; cols = ["#CCCCCC"] + cols
ypos = np.arange(len(labels))
a.barh(ypos, vals, color=cols, edgecolor="0.35", linewidth=0.5)
a.set_yticks(ypos); a.set_yticklabels(labels, fontsize=10)
for i, v in enumerate(vals):
    a.text(v + 0.3, i, f"{v:.1f}%", va="center", fontsize=9)
a.set_xticks([]); a.set_xlim(0, max(vals) * 1.16)
a.spines[["top", "right", "bottom"]].set_visible(False)
a.margins(y=0.008)
save(fig, "panelC_bar")

# ---- D: wide panel -- spider (dotted cells + edges) on the LEFT, legend on the RIGHT ----
g = ed.groupby("receiving_cell").agg(ntype=("sending_type", "nunique"),
                                     tot=("score", "sum")).sort_values(["ntype", "tot"], ascending=False)
rcell = g.index[0]
ein = ed[ed.receiving_cell == rcell].sort_values("score")
## pad = half-width of the window around the focal cell, in microns. 60 until
## 2026-11-17; 38 chosen by NW (co-author C. Kuo asked for a tighter crop) so the
## 18 edges fill the panel and one ring of neighbors stays visible.
rx, ry = meta.loc[rcell, ["x", "y"]]; pad = 38
fig, axs = plt.subplots(figsize=(5.0, 5.0))
near = meta[(meta.x.between(rx - pad, rx + pad)) & (meta.y.between(ry - pad, ry + pad))]
axs.scatter(near.x, near.y, c="0.85", s=18, linewidths=0)
types = ein.sending_type.unique().tolist()
pal = {t: ctcol(t) for t in types}
segs2 = np.stack([ein[["x1", "y1"]].values, ein[["x2", "y2"]].values], axis=1)
axs.add_collection(LineCollection(segs2, colors=[pal[t] for t in ein.sending_type],
                                  linewidths=1.6, alpha=0.9))
axs.scatter([rx], [ry], c="red", s=120, marker="*", zorder=5)
csv = cs[(cs.cell == rcell) & (cs.ligand == LIG) & (cs.receptor == REC)].score.sum()
cmv = cm[(cm.cell == rcell) & (cm.ligand == LIG) & (cm.receptor == REC)].score.sum()
axs.text(0.02, 0.98,
         f"NICHESv2: {len(ein)} edges, {ein.sending_type.nunique()} sender types\n"
         f"CytoSignal: one value = {csv:.3g}\nCOMMOT: one value = {cmv:.3g}",
         transform=axs.transAxes, va="top", ha="left", fontsize=9,
         bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", lw=0.6))
axs.set_aspect("equal"); axs.invert_yaxis(); axs.margins(0.02); axs.axis("off")
# legend snug beneath the spider (2 columns), tiny gap
handles = [plt.Line2D([0], [0], color=pal[t], lw=2.6) for t in types]
leg = axs.legend(handles, types, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.01),
                 fontsize=10, frameon=False, handlelength=1.4, handletextpad=0.5,
                 columnspacing=1.4, labelspacing=0.5)
fig.savefig(os.path.join(OUT, "panelC_spider.png"), dpi=600,
            bbox_inches="tight", pad_inches=0.02, bbox_extra_artists=[leg])
plt.close(fig)

print(f"wrote panelC_edgemap, panelC_bar, panelC_spider | focal {rcell}: "
      f"{len(ein)} edges, {ein.sending_type.nunique()} types")

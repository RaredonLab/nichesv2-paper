#!/usr/bin/env python3
"""fig4_tool_comparison/fig4B_insitu.py

Fig. 4B: each tool's native in-situ output for Tgfb1-Tgfbr2 in section PNX7_F1_Ad.
NICHESv2 and CytoSignal: receiver score per cell (cells with no score drawn as 0;
color maximum at the 98th percentile of nonzero cells). COMMOT: the receiver vector
field averaged on a 55 x 55 grid (bins with >= 2 cells). The color bars keep their
numbers; no other text.
Input : fig4_tool_comparison/data/{nichesv2,cytosignal}/<section>/receiver_scores.parquet,
        data/commot/<section>/vectorfield_Tgfb1-Tgfbr2.parquet, data/inputs/<section>/meta.csv
Output: fig4_tool_comparison/panels/panelB_{NICHESv2,CytoSignal,COMMOT}.png (600 dpi)
Time  : about 2 seconds
"""
import os, sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir, SHARED
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = block_dir("fig4_tool_comparison", "data")
OUT = block_dir("fig4_tool_comparison", "panels")
SECTION, LIG, REC = "PNX7_F1_Ad", "Tgfb1", "Tgfbr2"

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
CBAR_FONT = 16   # bigger colourbar (scale bar) numbers

meta = pd.read_csv(os.path.join(D, "inputs", SECTION, "meta.csv")).set_index("cell")
X, Y = meta.x.values, meta.y.values


def receiver_vec(sub):
    v = pd.Series(0.0, index=meta.index)
    v.loc[sub.cell.values] = sub.score.values      # 0-fill absent cells
    return v.values


def save(fig, name):
    fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=600)
    plt.close(fig)


def scalar_map(tool_sub, name):
    d = pd.read_parquet(os.path.join(D, tool_sub, SECTION, "receiver_scores.parquet"))
    v = receiver_vec(d[(d.ligand == LIG) & (d.receptor == REC)])
    vmax = np.percentile(v[v > 0], 98)
    order = np.argsort(v)
    fig, ax = plt.subplots(figsize=(6.6, 6.2))
    sc = ax.scatter(X[order], Y[order], c=v[order], s=7, cmap="viridis",
                    vmin=0, vmax=vmax, linewidths=0, rasterized=True)
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
    cb = plt.colorbar(sc, ax=ax, shrink=0.62)            # rectangular bar, no arrowhead
    cb.ax.tick_params(labelsize=CBAR_FONT, length=4)     # numbers only, no label
    save(fig, name)
    print(f"{name}: {int((v>0).sum())} receivers, vmax {vmax:.3g}")


def grid_field(x, y, vx, vy, n=55, min_cells=2):
    xi = np.linspace(x.min(), x.max(), n + 1); yi = np.linspace(y.min(), y.max(), n + 1)
    ix = np.clip(np.digitize(x, xi) - 1, 0, n - 1); iy = np.clip(np.digitize(y, yi) - 1, 0, n - 1)
    gx, gy, gu, gv = [], [], [], []
    for a in range(n):
        for b in range(n):
            m = (ix == a) & (iy == b)
            if m.sum() >= min_cells:
                u, v = vx[m].mean(), vy[m].mean()
                if u * u + v * v > 0:
                    gx.append((xi[a]+xi[a+1])/2); gy.append((yi[b]+yi[b+1])/2); gu.append(u); gv.append(v)
    return map(np.array, (gx, gy, gu, gv))


def vector_field(name):
    vf = pd.read_parquet(os.path.join(D, "commot", SECTION, f"vectorfield_{LIG}-{REC}.parquet"))
    fig, ax = plt.subplots(figsize=(6.6, 6.2))
    ax.scatter(vf.x, vf.y, c="0.88", s=3, linewidths=0, rasterized=True)
    gx, gy, gu, gv = grid_field(vf.x.values, vf.y.values, vf.recv_vx.values, vf.recv_vy.values)
    mag = np.hypot(gu, gv)
    q = ax.quiver(gx, gy, gu, gv, mag, cmap="viridis", angles="xy",
                  scale_units="xy", pivot="mid", width=0.004)
    cb = plt.colorbar(q, ax=ax, shrink=0.62)
    cb.ax.tick_params(labelsize=CBAR_FONT, length=4)
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
    save(fig, name)
    print(f"{name}: {len(gx)} grid arrows")


scalar_map("nichesv2", "panelB_NICHESv2")
scalar_map("cytosignal", "panelB_CytoSignal")
vector_field("panelB_COMMOT")

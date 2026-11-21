#!/usr/bin/env python3
"""fig4_tool_comparison/04_commot_vectorfield.py

COMMOT's native in-situ output for one LR pair: per-cell signaling-direction vector
fields (Fig. 4B, COMMOT). Runs COMMOT on that single pair (about 1 minute), then
communication_direction(k = 5). Saves both fields per cell; Fig. 4B draws the
receiver field, averaged onto a grid as in COMMOT's own grid plots.

Input : fig4_tool_comparison/data/inputs/<section>/
Output: fig4_tool_comparison/data/commot/<section>/vectorfield_<lig>-<rec>.parquet
        fig4_tool_comparison/diagnostics/commot_vectorfield_<lig>-<rec>.png (sender | receiver)
Usage : python fig4_tool_comparison/04_commot_vectorfield.py [--section PNX7_F1_Ad] [--lrm Tgfb1 Tgfbr2]
Time  : about 1 minute
"""

import os, sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir, SHARED
import os, argparse
import numpy as np, pandas as pd
import scipy.io
import anndata as ad, scanpy as sc, commot as ct
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = block_dir("fig4_tool_comparison", "data")
OUT = block_dir("fig4_tool_comparison", "diagnostics")
DIS_THR = 25.0


def load_adata(section):
    d = os.path.join(D, "inputs", section)
    counts = scipy.io.mmread(os.path.join(d, "counts.mtx")).tocsr().T.tocsr()  # cells x genes
    genes = [l.strip() for l in open(os.path.join(d, "genes.tsv"))]
    meta = pd.read_csv(os.path.join(d, "meta.csv"))
    a = ad.AnnData(counts.astype(np.float32), obs=meta.set_index("cell"),
                   var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = meta[["x", "y"]].to_numpy(float)
    sc.pp.normalize_total(a, inplace=True); sc.pp.log1p(a)
    return a


def grid_field(x, y, vx, vy, n=55, min_cells=2):
    """Average per-cell vectors onto an n x n grid; return grid centres + mean vectors."""
    xi = np.linspace(x.min(), x.max(), n + 1); yi = np.linspace(y.min(), y.max(), n + 1)
    ix = np.clip(np.digitize(x, xi) - 1, 0, n - 1)
    iy = np.clip(np.digitize(y, yi) - 1, 0, n - 1)
    gx, gy, gu, gv = [], [], [], []
    for a in range(n):
        for b in range(n):
            m = (ix == a) & (iy == b)
            if m.sum() >= min_cells:
                u, v = vx[m].mean(), vy[m].mean()
                if u * u + v * v > 0:
                    gx.append((xi[a] + xi[a + 1]) / 2); gy.append((yi[b] + yi[b + 1]) / 2)
                    gu.append(u); gv.append(v)
    return map(np.array, (gx, gy, gu, gv))


def panel(ax, x, y, V, title):
    nz = int((np.hypot(V[:, 0], V[:, 1]) > 0).sum())
    gx, gy, gu, gv = grid_field(x, y, V[:, 0], V[:, 1])
    mag = np.hypot(gu, gv)
    ax.scatter(x, y, c="0.88", s=3, linewidths=0)
    q = ax.quiver(gx, gy, gu, gv, mag, cmap="viridis", angles="xy",
                  scale_units="xy", pivot="mid", width=0.004)
    plt.colorbar(q, ax=ax, shrink=0.55, label="flow magnitude")
    ax.set_title(f"{title}\n({nz} cells with non-zero vector; {len(gx)} grid arrows)",
                 fontsize=11)
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
    return nz


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--section", default="PNX7_F1_Ad")
    ap.add_argument("--lrm", nargs=2, default=["Tgfb1", "Tgfbr2"], metavar=("LIG", "REC"))
    args = ap.parse_args()
    lig, rec = args.lrm; lrm = f"{lig}|{rec}"

    a = load_adata(args.section)
    df = pd.DataFrame({"ligand": [lig], "receptor": [rec], "pathway": [lrm]})
    ct.tl.spatial_communication(a, database_name="vf", df_ligrec=df, dis_thr=DIS_THR,
                                heteromeric=True, heteromeric_rule="min")
    ct.tl.communication_direction(a, database_name="vf", lr_pair=(lig, rec), k=5)

    x, y = a.obsm["spatial"][:, 0], a.obsm["spatial"][:, 1]
    def vf(kind):
        keys = [k for k in a.obsm if f"{kind}_vf" in k and lig in k and rec in k]
        assert keys, f"no {kind} vf; obsm: {list(a.obsm)}"
        return np.asarray(a.obsm[keys[0]])
    Vs, Vr = vf("sender"), vf("receiver")

    # persist per-cell vector fields so downstream plotting (06) needs no COMMOT rerun
    vf_dir = os.path.join(D, "commot", args.section)
    os.makedirs(vf_dir, exist_ok=True)
    pd.DataFrame({"cell": a.obs_names, "x": x, "y": y,
                  "send_vx": Vs[:, 0], "send_vy": Vs[:, 1],
                  "recv_vx": Vr[:, 0], "recv_vy": Vr[:, 1]}
                 ).to_parquet(os.path.join(vf_dir, f"vectorfield_{lig}-{rec}.parquet"),
                              index=False)

    fig, ax = plt.subplots(1, 2, figsize=(17, 8.5))
    ns = panel(ax[0], x, y, Vs, "SENDER field (arrows at Tgfb1+ cells -> receivers)")
    nr = panel(ax[1], x, y, Vr, "RECEIVER field (arrows at Tgfbr2+ cells -> senders)")
    fig.suptitle(f"COMMOT native vector fields -- {lrm} ({args.section}). "
                 f"Gridded regional flow; individual sender-receiver edges not retained.",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    os.makedirs(OUT, exist_ok=True)
    f = os.path.join(OUT, f"commot_vectorfield_{lig}-{rec}.png")
    fig.savefig(f, dpi=150); plt.close(fig)
    print(f"wrote {f}  | sender nonzero cells={ns}, receiver nonzero cells={nr}")


if __name__ == "__main__":
    main()

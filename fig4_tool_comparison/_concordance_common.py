"""fig4_tool_comparison/_concordance_common.py

Helpers for 06_concordance_per_lrm.py. For each LR pair, cells scored > 0 by either
tool are compared ("union-nonzero"); cells both tools score 0 are left out, because
about half the cells lack the receptor and would tie at 0 in both tools.
"""

import os, sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir, SHARED
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata

D = block_dir("fig4_tool_comparison", "data")

TOOL_SUB = {"NICHESv2": "nichesv2", "CytoSignal": "cytosignal", "COMMOT": "commot"}


def load_tool(section, tool):
    d = pd.read_parquet(os.path.join(D, TOOL_SUB[tool], section, "receiver_scores.parquet"))
    d["lrm"] = d.ligand + "|" + d.receptor
    return d


def wide_by_lrm(section, tool):
    """dict lrm -> per-cell score vector (0-filled, aligned to section barcodes)."""
    cells = [l.strip() for l in open(os.path.join(D, "inputs", section, "barcodes.tsv"))]
    cidx = {c: i for i, c in enumerate(cells)}
    d = load_tool(section, tool)
    out = {}
    for lrm, g in d.groupby("lrm"):
        v = np.zeros(len(cells))
        v[[cidx[c] for c in g.cell.values]] = g.score.values
        out[lrm] = v
    return cells, out


def spearman(a, b):
    return np.corrcoef(rankdata(a), rankdata(b))[0, 1] if len(a) > 2 else np.nan


def per_lrm_table(w1, w2, ncell, min_nonzero=20):
    """DataFrame(lrm, rho, n_nonzero) on union-nonzero cells."""
    rows = []
    for lrm in sorted(set(w1) | set(w2)):
        a = w1.get(lrm, np.zeros(ncell)); b = w2.get(lrm, np.zeros(ncell))
        m = (a > 0) | (b > 0)
        if m.sum() < min_nonzero:
            continue
        rows.append((lrm, spearman(a[m], b[m]), int(m.sum())))
    return pd.DataFrame(rows, columns=["lrm", "rho", "n_nonzero"]).dropna()


def aggregate_rho(w1, w2):
    """Spearman of per-LRM puck totals -- the LOW-resolution comparison.

    Collapses cells entirely: each LRM contributes one number per tool (the sum of
    its per-cell receiver scores over the section), and the two tools are ranked
    across LRMs. This is the number that is high (~0.95-0.98) while the per-LRM,
    per-cell rho from per_lrm_table() is low; the contrast is the point of Fig 4A.
    Returns (rho, n_lrm) over the LRMs both tools scored.
    """
    lrms = sorted(set(w1) & set(w2))
    a = np.array([w1[l].sum() for l in lrms])
    b = np.array([w2[l].sum() for l in lrms])
    return spearman(a, b), len(lrms)


def union_xy(w1, w2, lrm, ncell):
    """log1p(score) x,y for the union-nonzero cells of one LRM."""
    a = w1.get(lrm, np.zeros(ncell)); b = w2.get(lrm, np.zeros(ncell))
    m = (a > 0) | (b > 0)
    return np.log1p(a[m]), np.log1p(b[m])

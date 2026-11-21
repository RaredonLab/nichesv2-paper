#!/usr/bin/env python3
"""fig4_tool_comparison/09_commot_pair_check.py

Two checks behind statements about COMMOT in the Fig. 4 section of Results, Table 1
and the Discussion, run on toy data with the same COMMOT as 03 (numpy < 2):

  1. spatial_communication() returns an n x n sender -> receiver matrix per LR pair
     (in .obsp), and its row and column sums equal the per-cell sender and receiver
     summaries (.obsm) that 03_run_commot.py reads. So COMMOT does keep cell pairs.
  2. A pair's score depends on other cells: adding one receiver near the sender
     changes the score of an unchanged sender -> receiver pair (1.00 -> 0.28),
     because optimal transport shares the sender's ligand among its receivers.
     A NICHESv2 edge score depends only on its two cells, so it would not change.

Input : none (toy data)
Output: printed, and fig4_tool_comparison/checks/commot_pair_check.txt
Usage : python fig4_tool_comparison/09_commot_pair_check.py
Time  : seconds
"""
import os
import sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir
import warnings
from pathlib import Path

import anndata
import commot as ct
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
LOG = Path(block_dir("fig4_tool_comparison", "checks")) / "commot_pair_check.txt"


def run(X, xy):
    """Run COMMOT on a toy dataset with one LR pair (LigA -> RecA)."""
    a = anndata.AnnData(X=np.array(X, float), var=pd.DataFrame(index=["LigA", "RecA"]))
    a.obsm["spatial"] = np.array(xy, float)
    ct.tl.spatial_communication(
        a, database_name="t", df_ligrec=pd.DataFrame([["LigA", "RecA", "P"]]),
        dis_thr=2.0, heteromeric=False, pathway_sum=False)
    return a


def main():
    out = []
    say = lambda s="": out.append(str(s))

    # 1) two senders (cells 0, 1) and one receiver (cell 2)
    a = run([[1, 0], [2, 0], [0, 3]], [[0, 0], [1, 0], [0.5, 1]])
    M = a.obsp["commot-t-LigA-RecA"].toarray()
    rs = a.obsm["commot-t-sum-receiver"]["r-LigA-RecA"].to_numpy()
    ss = a.obsm["commot-t-sum-sender"]["s-LigA-RecA"].to_numpy()
    say("CHECK 1: edge-level matrix returned by spatial_communication()")
    say(f"  obsp keys: {list(a.obsp)}")
    say(f"  sender x receiver matrix (rows send, columns receive):\n{np.round(M, 4)}")
    say(f"  column sums == obsm sum-receiver: {np.allclose(M.sum(0), rs)}")
    say(f"  row sums    == obsm sum-sender:   {np.allclose(M.sum(1), ss)}")

    # 2) same cells plus one extra receiver (cell 3) near sender 0
    b = run([[1, 0], [2, 0], [0, 3], [0, 3]],
            [[0, 0], [1, 0], [0.5, 1], [-0.5, 1]])
    M2 = b.obsp["commot-t-LigA-RecA"].toarray()
    say()
    say("CHECK 2: pair score depends on surrounding cells")
    say(f"  with an extra receiver (cell 3):\n{np.round(M2, 4)}")
    say(f"  edge 0 -> 2 before: {M[0, 2]:.4f}   after: {M2[0, 2]:.4f}")
    say("  (cells 0 and 2 are unchanged; a NICHESv2 product score for 0 -> 2 "
        "would stay 1 x 3 = 3)")

    text = "\n".join(out)
    print(text)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    LOG.write_text(text + "\n")
    print(f"\nwritten to {LOG}", file=sys.stderr)


if __name__ == "__main__":
    main()

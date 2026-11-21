#!/usr/bin/env python3
"""fig4_tool_comparison/06_concordance_per_lrm.py

Agreement among the three spatial tools, for every pair of tools, at two resolutions:
  per cell : for each LR pair, Spearman correlation of receiver scores across the
             union-nonzero cells (>= 20 cells). One value per LR pair (Fig. 4A, Fig. S3).
  per LRM  : Spearman correlation, across LR pairs, of each pair's section total.
CytoSignal vs COMMOT is the control pair (no NICHESv2), shown in Fig. S3.

Input : fig4_tool_comparison/data/{nichesv2,cytosignal,commot}/<section>/receiver_scores.parquet
Output: fig4_tool_comparison/data/aligned/perlrm_spearman_<t1>_vs_<t2>.csv (3),
        aggregate_spearman.csv
Usage : python fig4_tool_comparison/06_concordance_per_lrm.py [--section PNX7_F1_Ad]
Time  : about 15 seconds
"""

import os, sys
sys.path.insert(0, os.getcwd())
import os, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _concordance_common as C

# Every unordered pair of the three spatial tools. Order within a pair sets the
# CSV filename, so keep NICHESv2 first where it appears (10_panelA.py reads these).
PAIRS = [("NICHESv2", "CytoSignal"),
         ("NICHESv2", "COMMOT"),
         ("CytoSignal", "COMMOT")]


def run_pair(section, t1, t2, cache):
    for t in (t1, t2):
        if t not in cache:
            cache[t] = C.wide_by_lrm(section, t)
    cells, w1 = cache[t1]
    _, w2 = cache[t2]

    res = C.per_lrm_table(w1, w2, len(cells))
    os.makedirs(os.path.join(C.D, "aligned"), exist_ok=True)
    res.to_csv(os.path.join(C.D, "aligned",
                            f"perlrm_spearman_{t1}_vs_{t2}.csv"), index=False)

    agg, n_agg = C.aggregate_rho(w1, w2)
    q1, q3 = res.rho.quantile([.25, .75])
    print(f"{t1:>10} vs {t2:<11} aggregate rho {agg:.3f} (n={n_agg})   |   "
          f"per-cell median {res.rho.median():.3f} "
          f"IQR {q1:.3f}-{q3:.3f} (n={len(res)})")
    return dict(tool1=t1, tool2=t2, aggregate_rho=agg, n_lrm_aggregate=n_agg,
                percell_median_rho=res.rho.median(), n_lrm_percell=len(res))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--section", default="PNX7_F1_Ad")
    args = ap.parse_args()

    cache = {}
    rows = [run_pair(args.section, t1, t2, cache) for t1, t2 in PAIRS]
    pd.DataFrame(rows).to_csv(
        os.path.join(C.D, "aligned", "aggregate_spearman.csv"), index=False)


if __name__ == "__main__":
    main()

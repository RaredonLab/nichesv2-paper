#!/usr/bin/env python3
"""fig4_tool_comparison/03_run_commot.py

Runs COMMOT (optimal-transport cell-cell communication) on one section with the
shared inputs from 01. COMMOT is run per section, as NICHESv2 was.
  dis_thr = 25 um (matches the NICHESv2 radius); heteromeric = True, complexes split
  on "_" with the minimum across subunits (the NICHESv2 rule). COMMOT expects
  log-normalized input, so counts are normalized to the median total and log1p'd.
Only LR pairs whose every subunit is in the 480-gene panel are kept (558).
COMMOT needs numpy < 2 (it uses np.Inf); see environment/.
Its sum-sender / sum-receiver tables include a "total-total" pseudo-pair, dropped here.

Input : fig4_tool_comparison/data/inputs/<section>/
Output: fig4_tool_comparison/data/commot/<section>/receiver_scores.parquet,
        sender_scores.parquet (cell, ligand, receptor, score), run_info.json
Usage : python fig4_tool_comparison/03_run_commot.py [--section PNX7_F1_Ad]
Time  : about 50 minutes (single-threaded)
"""

import os, sys
sys.path.insert(0, os.getcwd())
from config.paths import block_dir, SHARED
import os, sys, json, time, argparse
import importlib.metadata as _md
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
import commot as ct

IN_DIR = block_dir("fig4_tool_comparison", "data", "inputs")
OUT_DIR = block_dir("fig4_tool_comparison", "data", "commot")

DIS_THR = 25.0        # microns; matches NICHESv2 rad = 25


def load_section(section):
    """Read the shared inputs into an AnnData (cells x genes, log-normalised)."""
    d = os.path.join(IN_DIR, section)
    # counts.mtx is genes x cells -> transpose to cells x genes for AnnData
    counts = scipy.io.mmread(os.path.join(d, "counts.mtx")).tocsr().T.tocsr()
    genes = [l.strip() for l in open(os.path.join(d, "genes.tsv"))]
    barcodes = [l.strip() for l in open(os.path.join(d, "barcodes.tsv"))]
    meta = pd.read_csv(os.path.join(d, "meta.csv"))
    assert list(meta["cell"]) == barcodes, "meta/barcode order mismatch"

    adata = ad.AnnData(
        X=counts.astype(np.float32),
        obs=meta.set_index("cell"),
        var=pd.DataFrame(index=genes),
    )
    adata.obsm["spatial"] = meta[["x", "y"]].to_numpy(dtype=float)

    # COMMOT expects log-normalised expression
    sc.pp.normalize_total(adata, inplace=True)
    sc.pp.log1p(adata)
    return adata, meta


def load_lr(section, genes):
    """Harmonised LR pairs as a COMMOT df_ligrec (ligand, receptor, pathway).

    Keep only pairs whose every (possibly complex, '_'-joined) subunit is in the
    panel -- exactly the availability rule NICHESv2 applies."""
    d = os.path.join(IN_DIR, section)
    lr = pd.read_csv(os.path.join(d, "lr_pairs.csv"))
    gene_set = set(genes)

    def available(sym):
        return all(g in gene_set for g in str(sym).split("_"))

    keep = lr[lr["ligand"].map(available) & lr["receptor"].map(available)].copy()
    # third column = pathway; we have none, so use the LR id itself (no pathway_sum)
    keep["pathway"] = keep["ligand"] + "-" + keep["receptor"]
    return keep[["ligand", "receptor", "pathway"]].reset_index(drop=True)


def to_long(df_wide, barcodes, kind):
    """COMMOT obsm sender/receiver frame (cells x 's-lig-rec' cols) -> long table."""
    prefix = "s-" if kind == "sender" else "r-"
    cols = [c for c in df_wide.columns if c.startswith(prefix)]
    sub = df_wide[cols].copy()
    sub.index = barcodes
    long = sub.reset_index(names="cell").melt(
        id_vars="cell", var_name="pair", value_name="score")
    long = long[long["score"] > 0].copy()                      # keep non-zero only
    # 's-Ligand-Receptor' -> ligand, receptor
    parts = long["pair"].str.slice(2).str.split("-", n=1, expand=True)
    long["ligand"], long["receptor"] = parts[0], parts[1]
    # Drop COMMOT's 'total-total' aggregate pseudo-pair (not a real LR pair)
    long = long[(long["ligand"] != "total") & (long["receptor"] != "total")]
    return long[["cell", "ligand", "receptor", "score"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--section", default="PNX7_F1_Ad")
    args = ap.parse_args()
    section = args.section

    out = os.path.join(OUT_DIR, section)
    os.makedirs(out, exist_ok=True)

    t0 = time.time()
    adata, meta = load_section(section)
    df_lr = load_lr(section, list(adata.var_names))
    t_load = time.time() - t0
    print(f"[commot] {section}: {adata.n_obs} cells x {adata.n_vars} genes | "
          f"{len(df_lr)} LR pairs available", flush=True)

    t1 = time.time()
    ct.tl.spatial_communication(
        adata,
        database_name="harmonised",
        df_ligrec=df_lr,
        dis_thr=DIS_THR,
        heteromeric=True,
        heteromeric_rule="min",
        heteromeric_delimiter="_",
        pathway_sum=False,
    )
    t_run = time.time() - t1

    barcodes = list(adata.obs_names)
    recv = to_long(adata.obsm["commot-harmonised-sum-receiver"], barcodes, "receiver")
    send = to_long(adata.obsm["commot-harmonised-sum-sender"], barcodes, "sender")
    recv.to_parquet(os.path.join(out, "receiver_scores.parquet"), index=False)
    send.to_parquet(os.path.join(out, "sender_scores.parquet"), index=False)

    info = dict(
        section=section, n_cells=int(adata.n_obs), n_genes=int(adata.n_vars),
        n_lr_pairs=int(len(df_lr)), dis_thr=DIS_THR,
        n_receiver_nonzero=int(len(recv)), n_sender_nonzero=int(len(send)),
        load_seconds=round(t_load, 1), run_seconds=round(t_run, 1),
        commot_version=_md.version("commot"),
    )
    with open(os.path.join(out, "run_info.json"), "w") as f:
        json.dump(info, f, indent=2)
    print(f"[commot] done in {t_run:.1f}s run ({t_load:.1f}s load); "
          f"wrote {len(recv)} receiver / {len(send)} sender rows", flush=True)


if __name__ == "__main__":
    main()

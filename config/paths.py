"""config/paths.py

Python counterpart of config/paths.R: the same two settings, read the same way.
  NICHESV2_PAPER_GEO   the PPLR Seurat object from GEO (not read by Python scripts)
  NICHESV2_PAPER_DATA  the folder for all outputs
Environment variables win; otherwise the values in config/paths_local.R are used.

Run Python scripts from the repository root, for example:
  python fig4_tool_comparison/03_run_commot.py
Each script puts the repository root on sys.path and does `from config.paths import ...`.
"""
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(os.getcwd(), "config", "paths.R")):
    raise SystemExit("Run scripts from the repository root (the folder that contains config/).")


def _from_local(name):
    f = os.path.join(ROOT, "config", "paths_local.R")
    if not os.path.exists(f):
        return None
    m = re.search(rf'^\s*{name}\s*<-\s*"([^"]+)"', open(f).read(), flags=re.M)
    return m.group(1) if m else None


DATA_DIR = os.environ.get("NICHESV2_PAPER_DATA") or _from_local("DATA_DIR")
if not DATA_DIR:
    raise SystemExit("Set NICHESV2_PAPER_DATA, or create config/paths_local.R (see config/paths.R).")
SHARED = os.path.join(DATA_DIR, "shared")


def block_dir(block, *parts):
    """Output folder of one block, created on first use."""
    d = os.path.join(DATA_DIR, block, *parts)
    os.makedirs(d, exist_ok=True)
    return d

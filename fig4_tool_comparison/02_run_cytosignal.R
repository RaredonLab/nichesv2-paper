## fig4_tool_comparison/02_run_cytosignal.R
## Runs CytoSignal on one section with the shared inputs from 01. CytoSignal gives
## each RECEIVER cell one score per LR pair, a diffusion-weighted composite over its
## neighbors, so the score cannot be traced back to individual senders.
##
## Database: CytoSignal does not take a plain LR table, so a custom database is built
## from the shared pairs with formatLRDB(): every pair labeled "diffusion-dependent",
## and gene symbols used as their own UniProt ids (uppercased, as changeUniprot()
## expects). Neighborhood scale matched to NICHESv2 and COMMOT: inferEpsParams(
## r.eps.real = 25) sets the kernel to decay at 25 um (a soft Gaussian, where
## NICHESv2 uses a hard 25 um cutoff). QC thresholds of 1 keep essentially all cells.
##
## CytoSignal's compiled code needs a Fortran runtime. On macOS, install gfortran
## (for example conda install -c conda-forge gfortran) and run with
## DYLD_FALLBACK_LIBRARY_PATH pointing at its lib folder (see environment/).
## Input : fig4_tool_comparison/data/inputs/<section>/
## Output: fig4_tool_comparison/data/cytosignal/<section>/receiver_scores.parquet
##           (cell, ligand, receptor, score), run_info.json
## Usage : Rscript fig4_tool_comparison/02_run_cytosignal.R [section]
## Time  : about 15 seconds

source("config/paths.R")
suppressMessages({
  library(cytosignal)
  library(Matrix)
  library(arrow)
  library(jsonlite)
})

args    <- commandArgs(TRUE)
section <- if (length(args) >= 1) args[1] else "PNX7_F1_Ad"
.log <- function(...) message(paste0(...))

R.EPS.REAL   <- 25     # microns: kernel decay radius, matches NICHESv2 rad = 25
SCALE.FACTOR <- 1      # coords already in microns -> 1 coordinate unit = 1 micron

in.dir  <- block_dir("fig4_tool_comparison", "data", "inputs", section)
out.dir <- block_dir("fig4_tool_comparison", "data", "cytosignal", section)

## -- 1. Load shared inputs ----------------------------------------------------
.log("CytoSignal :: section ", section)
counts <- as(Matrix::readMM(file.path(in.dir, "counts.mtx")), "CsparseMatrix")
genes  <- readLines(file.path(in.dir, "genes.tsv"))
bc     <- readLines(file.path(in.dir, "barcodes.tsv"))
dimnames(counts) <- list(genes, bc)                 # genes x cells (CytoSignal orientation)

meta <- read.csv(file.path(in.dir, "meta.csv"), stringsAsFactors = FALSE)
stopifnot(identical(meta$cell, bc))
loc  <- as.matrix(meta[, c("x", "y")]); rownames(loc) <- meta$cell
clusters <- factor(meta$celltype); names(clusters) <- meta$cell

lr <- read.csv(file.path(in.dir, "lr_pairs.csv"), stringsAsFactors = FALSE)
.log("  ", ncol(counts), " cells x ", nrow(counts), " genes | ", nrow(lr), " LR pairs")

## -- 2. Build a custom CytoSignal database from the harmonised pairs ----------
## Gene->UniProt identity map over all panel genes (uppercased to match
## changeUniprot(), which uppercases expression rownames internally).
u.genes <- toupper(genes)
g_to_u  <- data.frame(gene_name = u.genes, uniprot = u.genes,
                      stringsAsFactors = FALSE)
g_to_u  <- g_to_u[!duplicated(g_to_u$gene_name), ]

## Wide subunit tables: one column per complex component (split on "_"), NA-padded.
.split_wide <- function(x, prefix) {
  parts <- strsplit(toupper(x), "_", fixed = TRUE)
  k <- max(lengths(parts))
  m <- matrix(NA_character_, nrow = length(x), ncol = k)
  for (i in seq_along(parts)) m[i, seq_along(parts[[i]])] <- parts[[i]]
  colnames(m) <- paste0(prefix, seq_len(k))
  as.data.frame(m, stringsAsFactors = FALSE)
}
cpi.id <- sprintf("CPI-H%05d", seq_len(nrow(lr)))    # stable synthetic ids
ligands_df   <- cbind(cpi_cc_id = cpi.id, .split_wide(lr$ligand,   "ligand"))
receptors_df <- cbind(cpi_cc_id = cpi.id, .split_wide(lr$receptor, "receptor"))
interaction_type_df <- data.frame(cpi_cc_id = cpi.id,
                                  interaction_type = "diffusion-dependent",
                                  stringsAsFactors = FALSE)

db <- formatLRDB(interaction_type_df, ligands_df, receptors_df, g_to_u)

## Augment the 3-column intr.index with the orientation flags the reporting
## helpers expect (partner_a = ligand, partner_b = receptor -> recep on b).
db$intr.index$partner_a_is_recep <- FALSE
db$intr.index$partner_b_is_recep <- TRUE
db$intr.index$recep_flag <- 1L
db$intr.index$order_flag <- 1L
rownames(db$intr.index) <- db$intr.index$id_cp_interaction
.log("  custom DB: ", length(unique(db$db.diff$combined)), " diffusion interactions")

## -- 3. CytoSignal pipeline ---------------------------------------------------
t0 <- proc.time()["elapsed"]
cs <- createCytoSignal(raw.data = counts, cells.loc = loc, clusters = clusters)
cs <- addIntrDB(cs, g_to_u, db$db.diff, db$db.cont, db$intr.index)

## Permissive QC: keep essentially all cells/genes so the cell set matches the
## other tools (Xenium panels are shallow; the default thresh = 300 is for scRNA).
cs <- removeLowQuality(cs, counts.thresh = 1, gene.thresh = 1)
cs <- changeUniprot(cs)

cs <- inferEpsParams(cs, scale.factor = SCALE.FACTOR, r.eps.real = R.EPS.REAL)
cs <- findNN(cs)
cs <- imputeLR(cs)
set.seed(42)
cs <- inferIntrScore(cs, intr.type = "diff")
t.run <- unname(proc.time()["elapsed"] - t0)

## -- 4. Extract per-cell (receiver) score matrix -> long table ----------------
## inferScoreLR stores the result under a computed key (e.g. "diffusion-Raw");
## cs@lrscore[["default"]] points to it. Rows = cells (receivers), cols = the
## synthetic CPI ids we assigned, which map back to lr rows.
score.key <- cs@lrscore[["default"]]
.log("  score slot key: ", score.key)
sc.mat <- cs@lrscore[[score.key]]@score     # cells x interactions (receiver LRscore)
rn <- rownames(sc.mat); cn <- colnames(sc.mat)
ridx <- match(cn, cpi.id)                   # column -> lr row

sc <- as(sc.mat, "TsparseMatrix")           # i,j,x triplets, non-zero only
long <- data.frame(
  cell     = rn[sc@i + 1L],
  ligand   = lr$ligand[ridx][sc@j + 1L],
  receptor = lr$receptor[ridx][sc@j + 1L],
  score    = sc@x,
  stringsAsFactors = FALSE
)
long <- long[long$score > 0, ]
write_parquet(long, file.path(out.dir, "receiver_scores.parquet"))

info <- list(
  section = section,
  n_cells_input = ncol(counts), n_cells_scored = nrow(sc),
  n_genes = nrow(counts), n_lr_pairs = nrow(lr),
  n_interactions_scored = ncol(sc.mat),
  n_receiver_nonzero = nrow(long),
  r_eps_real_um = R.EPS.REAL, scale_factor = SCALE.FACTOR,
  interaction_type = "all diffusion-dependent (Path A)",
  run_seconds = round(t.run, 1),
  cytosignal_version = as.character(packageVersion("cytosignal"))
)
write_json(info, file.path(out.dir, "run_info.json"), auto_unbox = TRUE, pretty = TRUE)
.log("  done in ", round(t.run, 1), "s; wrote ", nrow(long), " receiver rows")

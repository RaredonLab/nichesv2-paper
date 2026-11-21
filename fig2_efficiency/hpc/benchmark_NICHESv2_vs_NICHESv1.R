## ─────────────────────────────────────────────────────────────────────────────
## NICHESv2 vs NICHESv1 Benchmarking
## Dataset:  Xenium 24-puck Seurat object (PPLR.polished)
## Settings: radius mode, rad = 25, FANTOM5 LR database
## Metrics:  runtime (seconds), peak memory (MB)
## ─────────────────────────────────────────────────────────────────────────────
## WORKFLOW
##   Step 1 — Run the EXPLORATORY section to see how many cells each crop
##            size yields in total (sum across all 24 pucks).  Adjust
##            CROP_HALF_WIDTHS until the range of cell counts matches your
##            benchmarking plan, then proceed.
##   Step 2 — Run the BENCHMARKING section.
##   Step 3 — Run the OUTPUT section to save results and plots.
## ─────────────────────────────────────────────────────────────────────────────

## ── LIBRARIES & HELPERS ──────────────────────────────────────────────────────

library(Seurat)
library(NICHES)      # NICHESv1
library(NICHESv2)    # NICHESv2  (or: devtools::load_all("path/to/NICHESv2-NW"))
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

setwd("~/project/NICHESv2/Benchmarking")
source("benchmark_helpers.R")

## ── PARAMETERS ───────────────────────────────────────────────────────────────

SEURAT_PATH   <- "~/project/PPLR_Xenium/PPLR.polished.with.territory.and.neighborhood.2025-11-17.Robj"
PUCK_COL      <- "TMA"
X_COL         <- "x"
Y_COL         <- "y"
CELL_TYPE_COL <- "Type.6"
ASSAY         <- "Xenium"
SPECIES       <- "rat"
RAD           <- 25

# Half-widths of square bounding box (microns). Adjust after Step 1.
CROP_HALF_WIDTHS <- c(100, 150, 200, 300, 400, 500, 600)

# n.cores values to benchmark for NICHESv2.
# Note: aggregate_NICHESObject() uses sparse matrix math and ignores n.cores;
# parallelism only applies to the LR scoring step in create_NICHESObject().
N_CORES <- c(1L, 2L, 4L)

OUTPUT_DIR <- getwd()

## ── LOAD DATA ────────────────────────────────────────────────────────────────

message("Loading Seurat object (this may take a moment)...")
env <- new.env()
load(SEURAT_PATH, envir = env)
seurat_obj <- env[["PPLR.polished"]]
rm(env)

puck_ids <- sort(unique(seurat_obj@meta.data[[PUCK_COL]]))
message(sprintf("Loaded. %d cells across %d pucks.", ncol(seurat_obj), length(puck_ids)))

# Pre-split metadata by puck and compute centroids once.
# puck_meta_list holds plain data.frames (no Seurat objects) for fast indexing.
puck_meta_list <- split(seurat_obj@meta.data, seurat_obj@meta.data[[PUCK_COL]])
puck_centroids <- lapply(puck_meta_list, function(meta) {
  get_puck_centroid(meta, X_COL, Y_COL)
})

## ════════════════════════════════════════════════════════════════════════════
## STEP 1 — EXPLORATORY: cell counts per crop size
## Run this block, inspect the output, then adjust CROP_HALF_WIDTHS above.
## The x-axis of the benchmark plot = total cells across all 24 pucks at
## a given crop half-width.
## ════════════════════════════════════════════════════════════════════════════

message("\n── Exploratory: counting cells per crop size ──")

# Fast count using pre-split metadata only (no Seurat subsetting)
explore_rows <- lapply(puck_ids, function(pid) {
  meta <- puck_meta_list[[pid]]
  cen  <- puck_centroids[[pid]]
  counts <- vapply(CROP_HALF_WIDTHS, function(hw) {
    count_crop_cells(meta, X_COL, Y_COL, cen$cx, cen$cy, hw)
  }, integer(1L))
  as.data.frame(
    setNames(as.list(counts), paste0("hw_", CROP_HALF_WIDTHS)),
    row.names = pid
  )
})
explore_df <- do.call(rbind, explore_rows)

message("\nCell counts per puck (rows) × crop half-width (columns):\n")
print(explore_df)

summary_df <- data.frame(
  crop_half_width = CROP_HALF_WIDTHS,
  min_cells       = apply(explore_df, 2, min),
  median_cells    = apply(explore_df, 2, median),
  max_cells       = apply(explore_df, 2, max),
  total_cells     = apply(explore_df, 2, sum)   # this is the benchmark x-axis
)
message("\nSummary across all pucks (total_cells = benchmark x-axis):\n")
print(summary_df, row.names = FALSE)

# Quick exploration plot
explore_long <- pivot_longer(
  cbind(puck = rownames(explore_df), explore_df),
  cols         = starts_with("hw_"),
  names_to     = "hw_label",
  names_prefix = "hw_",
  values_to    = "n_cells"
) |> mutate(crop_half_width = as.numeric(hw_label))

p_explore <- ggplot(explore_long,
                    aes(x = crop_half_width, y = n_cells, group = puck, color = puck)) +
  geom_line(alpha = 0.6) +
  geom_point(size = 1.5) +
  labs(title = "Cells captured per crop size (each line = one puck)",
       x = "Crop half-width (microns)", y = "Number of cells", color = "Puck") +
  theme_bw(base_size = 11) +
  theme(legend.position = "right")

ggsave(file.path(OUTPUT_DIR, "explore_crop_sizes.pdf"), p_explore,
       width = 8, height = 5)
message("\nExploration plot saved → explore_crop_sizes.pdf")
message("── Adjust CROP_HALF_WIDTHS if needed, then run Step 2 ──\n")

## ════════════════════════════════════════════════════════════════════════════
## STEP 2 — BENCHMARKING
##
## For each crop_half_width:
##   1. Collect barcodes from all puck crops via metadata filtering, then
##      one subset() call → combined Seurat object.
##      Total cells in the combined object = benchmark x-axis value.
##   2. NICHESv2: run directly on combined object (no sample.col needed).
##      Repeated for each value in N_CORES.
##   3. NICHESv1: run directly on combined object.
##   Splitting by puck is unnecessary: rad = 25 microns guarantees no
##   cross-puck edges form, so both tools produce identical results to a
##   per-puck run without any splitting overhead.
## ════════════════════════════════════════════════════════════════════════════

message("Pre-loading FANTOM5 LR database...")
lrm_db <- load_LRM_database("fantom5", species = SPECIES)

results  <- list()
row_idx  <- 1L

for (hw in CROP_HALF_WIDTHS) {
  
  message(sprintf("\n══ crop_half_width = %d ══════════════════════════", hw))
  
  # ── Build combined object: collect barcodes from metadata, one subset() ──
  combined_obj <- crop_all_pucks(seurat_obj, puck_meta_list, puck_centroids,
                                 X_COL, Y_COL, hw)
  
  if (is.null(combined_obj)) {
    message("  No cells returned for this hw — skipping."); next
  }
  
  n_total <- ncol(combined_obj)
  message(sprintf("  Combined object: %d cells across %d pucks",
                  n_total, length(unique(combined_obj@meta.data[[PUCK_COL]]))))
  
  # Extract count matrix + metadata once for NICHESv2
  inputs_v2 <- extract_NICHESInputs_Seurat(combined_obj, assay = ASSAY,
                                           layer = "counts", verbose = FALSE)
  
  # ── NICHESv2 (n.cores sweep) ────────────────────────────────────────────
  for (nc in N_CORES) {
    message(sprintf("  NICHESv2 | n.cores = %d ...", nc))
    
    bm <- benchmark_run(function() {
      create_NICHESObject(
        count.mtx     = inputs_v2$count.mtx,
        meta.data     = inputs_v2$meta.data,
        LRM.db        = lrm_db,
        mode          = "spatial",
        species       = SPECIES,
        rad           = RAD,
        cell.type.col = CELL_TYPE_COL,
        n.cores       = nc,
        verbose       = FALSE
      )
    })
    
    results[[row_idx]] <- data.frame(
      crop_hw  = hw,  n_cells  = n_total,
      tool     = "NICHESv2", n_cores = nc,
      time_sec = bm$time_sec, mem_mb = bm$mem_mb,
      success  = bm$success, stringsAsFactors = FALSE
    )
    row_idx <- row_idx + 1L
    rm(bm); invisible(gc())
  }
  
  rm(inputs_v2)
  
  # ── NICHESv1 ────────────────────────────────────────────────────────────
  # Because we use radius mode with rad = 25 microns, cells from different
  # pucks are never spatial neighbors, so no cross-puck edges form.
  # Running on the combined object is therefore equivalent to running per-puck
  # and merging, with no splitting overhead needed.
  message("  NICHESv1 ...")
  
  bm <- benchmark_run(function() {
    RunNICHES(
      object             = combined_obj,
      assay              = ASSAY,
      species            = SPECIES,
      LR.database        = "fantom5",
      k                  = NULL,
      rad.set            = RAD,
      position.x         = X_COL,
      position.y         = Y_COL,
      cell_types         = CELL_TYPE_COL,
      meta.data.to.map   = names(combined_obj@meta.data),
      CellToCellSpatial  = TRUE,
      CellToNeighborhood = FALSE,
      NeighborhoodToCell = FALSE,
      CellToCell         = FALSE,
      SystemToCell       = FALSE,
      CellToSystem       = FALSE
    )
  })
  
  results[[row_idx]] <- data.frame(
    crop_hw  = hw,  n_cells  = n_total,
    tool     = "NICHESv1", n_cores = NA_integer_,
    time_sec = bm$time_sec, mem_mb = bm$mem_mb,
    success  = bm$success, stringsAsFactors = FALSE
  )
  row_idx <- row_idx + 1L
  rm(bm, combined_obj); invisible(gc())
}

## ════════════════════════════════════════════════════════════════════════════
## STEP 3 — OUTPUT: save results and plots
## ════════════════════════════════════════════════════════════════════════════

df <- bind_rows(results)
write.csv(df, file.path(OUTPUT_DIR, "benchmark_results.csv"), row.names = FALSE)
message(sprintf("\nResults saved → benchmark_results.csv  (%d rows, %d successful)",
                nrow(df), sum(df$success)))

## ════════════════════════════════════════════════════════════════════════════
## STEP 4 — PLOTS: runtime and memory, saved as separate figures
## ════════════════════════════════════════════════════════════════════════════

p_time <- plot_runtime(df, rad = RAD)
ggsave(file.path(OUTPUT_DIR, "benchmark_runtime.pdf"), p_time, width = 7, height = 5)
ggsave(file.path(OUTPUT_DIR, "benchmark_runtime.png"), p_time, width = 7, height = 5, dpi = 300)

p_mem <- plot_memory(df, rad = RAD)
ggsave(file.path(OUTPUT_DIR, "benchmark_memory.pdf"), p_mem, width = 7, height = 5)
ggsave(file.path(OUTPUT_DIR, "benchmark_memory.png"), p_mem, width = 7, height = 5, dpi = 300)

## ════════════════════════════════════════════════════════════════════════════
## STEP 5 — EXTRAPOLATION: power-law scaling fits + atlas-scale projection
## ════════════════════════════════════════════════════════════════════════════
## Fits a log-log linear model (value = a * n_cells^b) to the measured points
## for each tool / core setting, then projects runtime and peak memory to
## atlas-scale cell counts well beyond the benchmark range. These are
## extrapolations to illustrate the scaling trend, NOT exact predictions.
## Runnable standalone: if df is not in memory it is read from the saved CSV.

if (!exists("df")) df <- read.csv(file.path(OUTPUT_DIR, "benchmark_results.csv"))

TARGET_CELLS <- c(1e6, 3e6)   # cell counts to extrapolate to

fit_scaling <- function(d) {
  # d: data.frame with columns n_cells, value  ->  value = a * n_cells^b
  m <- lm(log(value) ~ log(n_cells), data = d)
  list(a = unname(exp(coef(m)[1])), b = unname(coef(m)[2]),
       r2 = summary(m)$r.squared)
}

groups <- df %>%
  filter(success) %>%
  mutate(grp = ifelse(tool == "NICHESv1", "NICHESv1",
                      sprintf("NICHESv2 (%d core)", n_cores)))

extrap_rows <- list(); k <- 1L
for (metric in c("time_sec", "mem_mb")) {
  for (g in unique(groups$grp)) {
    sub <- groups %>% filter(grp == g) %>% transmute(n_cells, value = .data[[metric]])
    if (nrow(sub) < 3) next
    fit <- fit_scaling(sub)
    for (N in TARGET_CELLS) {
      extrap_rows[[k]] <- data.frame(
        metric = metric, group = g, exponent_b = fit$b, r2 = fit$r2,
        target_cells = N, projected = fit$a * N ^ fit$b,
        stringsAsFactors = FALSE)
      k <- k + 1L
    }
  }
}
extrap <- bind_rows(extrap_rows)

# Human-readable projection (hours for runtime, GB for memory)
extrap_summary <- extrap %>%
  mutate(projected_readable = ifelse(
    metric == "time_sec", sprintf("%.1f h", projected / 3600),
    sprintf("%.0f GB", projected / 1024))) %>%
  arrange(metric, target_cells, group)
message("\n── Atlas-scale projections ──")
print(extrap_summary)
write.csv(extrap, file.path(OUTPUT_DIR, "benchmark_extrapolation.csv"), row.names = FALSE)

# Fold difference: NICHESv1 vs NICHESv2 (4 core) at each target
fold <- extrap %>%
  filter(group %in% c("NICHESv1", "NICHESv2 (4 core)")) %>%
  select(metric, group, target_cells, projected) %>%
  tidyr::pivot_wider(names_from = group, values_from = projected) %>%
  mutate(fold_v1_over_v2 = `NICHESv1` / `NICHESv2 (4 core)`)
message("\n── Fold difference (NICHESv1 / NICHESv2 4-core) ──")
print(fold)

## ── Optional Fig. 2c: measured points + fitted scaling extended to atlas scale
line_df <- do.call(rbind, lapply(c("time_sec", "mem_mb"), function(metric) {
  do.call(rbind, lapply(unique(groups$grp), function(g) {
    sub <- groups %>% filter(grp == g) %>% transmute(n_cells, value = .data[[metric]])
    if (nrow(sub) < 3) return(NULL)
    fit <- fit_scaling(sub)
    xs  <- 10 ^ seq(log10(min(sub$n_cells)), log10(max(TARGET_CELLS)), length.out = 100)
    data.frame(metric = metric, grp = g, n_cells = xs, value = fit$a * xs ^ fit$b)
  }))
}))
pts_long <- groups %>%
  tidyr::pivot_longer(c(time_sec, mem_mb), names_to = "metric", values_to = "value")
metric_labs <- c(time_sec = "Runtime (s)", mem_mb = "Peak memory (MB)")
p_extrap <- ggplot() +
  geom_line(data = line_df, aes(n_cells, value, color = grp), linetype = "dashed") +
  geom_point(data = pts_long, aes(n_cells, value, color = grp)) +
  geom_vline(xintercept = 3e6, linetype = "dotted", color = "grey50") +
  facet_wrap(~ metric, scales = "free_y",
             labeller = labeller(metric = metric_labs)) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Number of cells (log scale)", y = NULL, color = NULL,
       title = "Measured benchmarks and power-law extrapolation to atlas scale",
       subtitle = "Points = measured; dashed = fitted scaling; dotted = 3,000,000 cells") +
  theme_bw()
ggsave(file.path(OUTPUT_DIR, "benchmark_extrapolation.pdf"), p_extrap, width = 9, height = 4.5)
ggsave(file.path(OUTPUT_DIR, "benchmark_extrapolation.png"), p_extrap, width = 9, height = 4.5, dpi = 300)
message("\nExtrapolation saved -> benchmark_extrapolation.{csv,pdf,png}")

message("Plots saved → benchmark_runtime.pdf/.png, benchmark_memory.pdf/.png")
## benchmark_helpers.R
## Helper functions for NICHESv2 vs NICHESv1 benchmarking.
## Source this file from the main script; do not run directly.

## ── SPATIAL HELPERS ──────────────────────────────────────────────────────────

#' Spatial centroid (median x, median y) of a metadata data.frame.
get_puck_centroid <- function(meta, x_col, y_col) {
  list(
    cx = median(meta[[x_col]], na.rm = TRUE),
    cy = median(meta[[y_col]], na.rm = TRUE)
  )
}

#' Count cells in a crop without subsetting the Seurat object (fast).
count_crop_cells <- function(meta, x_col, y_col, cx, cy, half_width) {
  x <- meta[[x_col]]
  y <- meta[[y_col]]
  sum(abs(x - cx) <= half_width & abs(y - cy) <= half_width, na.rm = TRUE)
}

#' Return barcodes of cells within a square bounding box centred at (cx, cy).
#' Operates on a plain metadata data.frame — no Seurat subsetting.
get_crop_barcodes <- function(meta, x_col, y_col, cx, cy, half_width) {
  x    <- meta[[x_col]]
  y    <- meta[[y_col]]
  keep <- abs(x - cx) <= half_width & abs(y - cy) <= half_width
  rownames(meta)[keep]
}

#' Collect barcodes from all pucks at a given half-width, then return a single
#' Seurat subset.  One subset() call total regardless of puck count — much
#' faster than subsetting per puck and merging.
crop_all_pucks <- function(seurat_obj, puck_meta_list, puck_centroids,
                           x_col, y_col, half_width, min_cells = 5L) {
  barcodes <- unlist(lapply(names(puck_meta_list), function(pid) {
    cen <- puck_centroids[[pid]]
    get_crop_barcodes(puck_meta_list[[pid]], x_col, y_col,
                      cen$cx, cen$cy, half_width)
  }), use.names = FALSE)
  
  if (length(barcodes) < min_cells) return(NULL)
  subset(seurat_obj, cells = barcodes)
}

## ── BENCHMARKING HELPER ──────────────────────────────────────────────────────

#' Run expr_fn() once and return elapsed time (seconds) and approximate
#' peak R heap usage (MB). gc(reset=TRUE) zeroes the "max used" counters
#' before the run so the post-run gc() reflects only that call's allocations.
benchmark_run <- function(expr_fn) {
  invisible(gc(reset = TRUE, full = TRUE))
  t0     <- proc.time()
  result <- tryCatch(expr_fn(), error = function(e) {
    message("  [ERROR] ", conditionMessage(e)); NULL
  })
  elapsed  <- (proc.time() - t0)[["elapsed"]]
  gc_stats <- gc(reset = FALSE, verbose = FALSE)
  peak_mb  <- sum(gc_stats[, 6])   # "max used (Mb)" column, Ncells + Vcells
  list(result = result, time_sec = elapsed, mem_mb = peak_mb,
       success = !is.null(result))
}

## ── PLOTTING HELPERS ─────────────────────────────────────────────────────────

#' Add a "label" column (display name) used by both plot functions.
#' NICHESv1 -> "NICHESv1"; NICHESv2 -> "NICHESv2 (N core[s])".
.add_benchmark_label <- function(df_ok) {
  df_ok$label <- ifelse(
    df_ok$tool == "NICHESv1",
    "NICHESv1",
    paste0("NICHESv2 (", df_ok$n_cores, " core",
           ifelse(df_ok$n_cores == 1, ")", "s)"))
  )
  df_ok
}

#' Build the color map (by n.cores) and a parallel linetype map. Linetype is
#' included as a second visual channel so that curves which are numerically
#' identical (e.g. n.cores = 2 and 4 with equal peak memory) remain
#' distinguishable even when their lines render on top of one another.
.benchmark_color_linetype_maps <- function(df_ok) {
  core_color_map <- c(
    "1" = "#ef4444",  # red
    "2" = "#eab308",  # yellow
    "4" = "#22c55e"   # green
  )
  core_linetype_map <- c("1" = "solid", "2" = "dashed", "4" = "dotted")
  
  v2_labels <- sort(grep("NICHESv2", unique(df_ok$label), value = TRUE))
  v2_cores  <- sub("NICHESv2 \\((\\d+).*", "\\1", v2_labels)
  
  list(
    color = setNames(c("#6366f1", core_color_map[v2_cores]),
                     c("NICHESv1", v2_labels)),
    linetype = setNames(c("solid", core_linetype_map[v2_cores]),
                        c("NICHESv1", v2_labels))
  )
}

#' Detect NICHESv2 n.cores pairs whose values are numerically identical
#' across all crop sizes, for a given metric column (e.g. "mem_mb").
#' Returns a one-line note for use as a plot caption, or NULL if no overlap.
detect_overlap_note <- function(df, metric_col, tol = 1e-6) {
  v2 <- df[df$tool == "NICHESv2" & df$success, c("crop_hw", "n_cores", metric_col)]
  if (nrow(v2) == 0) return(NULL)
  
  wide <- tidyr::pivot_wider(v2, names_from = n_cores, values_from = all_of(metric_col),
                             names_prefix = "core_")
  core_cols <- setdiff(names(wide), "crop_hw")
  if (length(core_cols) < 2) return(NULL)
  
  pairs <- combn(core_cols, 2, simplify = FALSE)
  overlapping <- Filter(function(p) {
    a <- wide[[p[1]]]; b <- wide[[p[2]]]
    length(a) == length(b) && all(abs(a - b) < tol, na.rm = TRUE)
  }, pairs)
  if (length(overlapping) == 0) return(NULL)
  
  labels <- vapply(overlapping, function(p) {
    sprintf("n.cores = %s & %s", sub("core_", "", p[1]), sub("core_", "", p[2]))
  }, character(1))
  paste0("Note: ", paste(labels, collapse = "; "), " curves overlap exactly (identical values).")
}

.benchmark_base_theme <- function() {
  ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      legend.position  = "top",
      legend.title     = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.caption     = ggplot2::element_text(size = 8.5, color = "gray45", hjust = 0)
    )
}

#' Runtime comparison plot: NICHESv1 vs NICHESv2 at each n.cores setting.
plot_runtime <- function(df, rad) {
  df_ok <- .add_benchmark_label(df[df$success, ])
  maps  <- .benchmark_color_linetype_maps(df_ok)
  note  <- detect_overlap_note(df, "time_sec")
  
  ggplot2::ggplot(df_ok,
                  ggplot2::aes(x = n_cells, y = time_sec, color = label, linetype = label)) +
    ggplot2::geom_point(alpha = 0.5, size = 1.8) +
    ggplot2::geom_smooth(method = "loess", se = TRUE, span = 0.8, linewidth = 0.9) +
    ggplot2::scale_color_manual(values = maps$color) +
    ggplot2::scale_linetype_manual(values = maps$linetype) +
    ggplot2::labs(
      title    = "Runtime: NICHESv2 vs NICHESv1",
      subtitle = sprintf("Xenium 24-puck dataset  |  radius mode, rad = %d", rad),
      x        = "Number of cells", y = "Runtime (seconds)",
      caption  = note
    ) +
    .benchmark_base_theme()
}

#' Memory comparison plot: NICHESv1 vs NICHESv2 at each n.cores setting.
#' Linetype differs by n.cores so numerically identical curves (e.g. 2 vs 4
#' cores) remain visually distinguishable even where they overlap exactly.
plot_memory <- function(df, rad) {
  df_ok <- .add_benchmark_label(df[df$success, ])
  maps  <- .benchmark_color_linetype_maps(df_ok)
  note  <- detect_overlap_note(df, "mem_mb")
  
  ggplot2::ggplot(df_ok,
                  ggplot2::aes(x = n_cells, y = mem_mb, color = label, linetype = label)) +
    ggplot2::geom_point(alpha = 0.5, size = 1.8) +
    ggplot2::geom_smooth(method = "loess", se = TRUE, span = 0.8, linewidth = 0.9) +
    ggplot2::scale_color_manual(values = maps$color) +
    ggplot2::scale_linetype_manual(values = maps$linetype) +
    ggplot2::labs(
      title    = "Memory usage: NICHESv2 vs NICHESv1",
      subtitle = sprintf("Xenium 24-puck dataset  |  radius mode, rad = %d", rad),
      x        = "Number of cells", y = "Peak memory (MB)",
      caption  = note
    ) +
    .benchmark_base_theme()
}


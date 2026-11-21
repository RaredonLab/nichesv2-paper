## fig2_efficiency/fig2ABCD_efficiency.R
## Fig. 2: speed and memory of NICHESv2 and NICHESv1, from the HPC benchmark table.
##   A  measured runtime (seconds)      C  projected runtime (hours)
##   B  measured peak memory (MB)       D  projected peak memory (TB)
## B and D show NICHESv1 and single-core NICHESv2 only: gc() measures the main R
## session, and with n.cores > 1 the scoring runs in worker processes it cannot see.
## Projections are power-law fits (least squares on log-log) extrapolated to the full
## PPLR atlas (330,317 cells). Okabe-Ito colors and distinct line types.
## Input : fig2_efficiency/hpc/benchmark_results.csv (made on the HPC, see hpc/README.md)
## Output: fig2_efficiency/panels/Figure2_panels_ABCD.{png,pdf} (600 dpi)
## Time  : seconds

source("config/paths.R")
suppressMessages({
  library(ggplot2); library(dplyr); library(patchwork); library(scales)
})

OUT <- block_dir("fig2_efficiency", "panels")
## display label per run (as .add_benchmark_label() in hpc/benchmark_helpers.R)
.add_benchmark_label <- function(df_ok) {
  df_ok$label <- ifelse(
    df_ok$tool == "NICHESv1",
    "NICHESv1",
    paste0("NICHESv2 (", df_ok$n_cores, " core",
           ifelse(df_ok$n_cores == 1, ")", "s)"))
  )
  df_ok
}

RAD     <- 25
ATLAS_N <- 330317          # full PPLR atlas cell count (x-axis maximum for C/D)
DPI     <- 600
df      <- read.csv("fig2_efficiency/hpc/benchmark_results.csv")

## ── Publication palette / linetypes / theme ─────────────────────────────────
LABELS <- c("NICHESv1", "NICHESv2 (1 core)", "NICHESv2 (2 cores)", "NICHESv2 (4 cores)")
# Okabe-Ito colorblind-safe colors; NICHESv1 black to stand out (and read in B&W)
CB_COLOR <- c("NICHESv1"           = "#000000",
              "NICHESv2 (1 core)"  = "#D55E00",  # vermillion
              "NICHESv2 (2 cores)" = "#E69F00",  # orange
              "NICHESv2 (4 cores)" = "#009E73")  # bluish green
# four distinct linetypes -> separable even in grayscale
CB_LINE  <- c("NICHESv1"           = "solid",
              "NICHESv2 (1 core)"  = "longdash",
              "NICHESv2 (2 cores)" = "dashed",
              "NICHESv2 (4 cores)" = "dotted")
# Memory panels (B, D) show single-core NICHESv2 only. gc() measures the main
# R session; for n.cores > 1 scoring runs in socket-cluster workers whose
# memory it cannot see, so the 2/4-core values are not totals and are not
# comparable with NICHESv1 (a single process).
MEM_LABELS <- c("NICHESv1", "NICHESv2 (1 core)")

## Text is scaled 1.5x relative to the original (base 11 -> 16.5); the canvas is
## unchanged, so the panels shrink to make room for the larger characters.
TXT <- 1.5
pub_theme <- function() {
  theme_classic(base_size = 11 * TXT) +
    theme(
      legend.position   = "top",
      legend.title      = element_blank(),
      legend.key.width  = unit(1.1, "cm"),
      axis.line         = element_line(color = "black", linewidth = 0.4),
      axis.ticks        = element_line(color = "black", linewidth = 0.4),
      axis.text         = element_text(color = "black"),
      plot.title        = element_text(face = "bold", size = 12 * TXT, color = "black"),
      plot.subtitle     = element_text(size = 9 * TXT, color = "black")
    )
}
add_scales <- function(p) {
  p +
    scale_color_manual(values = CB_COLOR, breaks = LABELS) +
    scale_linetype_manual(values = CB_LINE, breaks = LABELS)
}

df_ok        <- .add_benchmark_label(df[df$success, ])
# The CSV's `tool` column already says "NICHESv1", which is also the display
# name: the manuscript calls the original tool NICHESv1 throughout (advisor's
# request, 2026-09-28). The old rename to bare "NICHES" was removed.
df_ok$label  <- factor(df_ok$label, levels = LABELS)
stopifnot(!anyNA(df_ok$label))
df_ok        <- df_ok[order(df_ok$label, df_ok$n_cells), ]

## ── Panels A & B (measured): measured points connected by straight segments.
## Legend keyed off the line only (geom_point show.legend = FALSE) so it matches
## C/D exactly and patchwork collects a single shared legend.
measured_panel <- function(ycol, ytitle, title, labels = LABELS) {
  ggplot(df_ok[df_ok$label %in% labels, ],
         aes(n_cells, .data[[ycol]], color = label, linetype = label)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8, show.legend = FALSE) +
    scale_x_continuous(labels = label_number(scale_cut = cut_short_scale())) +
    labs(title = title,
         subtitle = sprintf("Xenium 24-puck dataset  |  radius mode, rad = %d", RAD),
         x = "Number of cells", y = ytitle) -> p
  add_scales(p) + pub_theme()
}
pA <- measured_panel("time_sec", "Runtime (seconds)",  "Runtime: NICHESv2 vs NICHESv1")
pB <- measured_panel("mem_mb",   "Peak memory (MB)",   "Memory usage: NICHESv2 vs NICHESv1",
                     labels = MEM_LABELS)

## ── Panels C & D (projected): power-law fit to full atlas ────────────────────
fit_pow <- function(d) { m <- lm(log(value) ~ log(n_cells), data = d)
  list(a = unname(exp(coef(m)[1])), b = unname(coef(m)[2])) }

build_proj <- function(metric_col, conv, labels = LABELS) {
  lines <- list(); pts <- list(); ends <- list(); k <- 1L
  for (lb in labels) {
    sub <- df_ok[df_ok$label == lb, c("n_cells", metric_col)]
    names(sub)[2] <- "value"
    fit <- fit_pow(sub)
    xs  <- seq(min(sub$n_cells), ATLAS_N, length.out = 300)
    lines[[k]] <- data.frame(label = lb, n_cells = xs, value = fit$a * xs^fit$b * conv)
    pts[[k]]   <- data.frame(label = lb, n_cells = sub$n_cells, value = sub$value * conv)
    ends[[k]]  <- data.frame(label = lb, value = fit$a * ATLAS_N^fit$b * conv)
    k <- k + 1L
  }
  fac <- function(d) { d$label <- factor(d$label, levels = LABELS); d }
  list(lines = fac(bind_rows(lines)), pts = fac(bind_rows(pts)), ends = bind_rows(ends))
}

proj_panel <- function(pr, title) {
  ggplot(pr$lines, aes(n_cells, value, color = label, linetype = label)) +
    geom_line(linewidth = 0.9) +
    geom_point(data = pr$pts, size = 1.8, show.legend = FALSE) +
    scale_x_continuous(labels = label_number(scale_cut = cut_short_scale()),
                       breaks = c(0, 1e5, 2e5, 3e5)) +
    labs(title = title,
         subtitle = sprintf("Power-law fit extrapolated to the %s-cell PPLR atlas",
                            format(ATLAS_N, big.mark = ",")),
         x = "Number of cells", y = NULL) -> p
  add_scales(p) + pub_theme()
}
prC <- build_proj("time_sec", 1 / 3600)          # -> hours
prD <- build_proj("mem_mb",   1 / (1024 * 1024), labels = MEM_LABELS)  # -> TB
pC  <- proj_panel(prC, "Projected runtime (hours)")
pD  <- proj_panel(prD, "Projected peak memory (TB)")

## ── Report projected endpoint values (for the caption) ──────────────────────
message("\n== Projected at ", format(ATLAS_N, big.mark = ","), " cells ==")
cat("Runtime (hours):\n"); print(transform(prC$ends, hours = round(value, 2))[c("label","hours")], row.names = FALSE)
cat("Memory (TB):\n");     print(transform(prD$ends, TB    = round(value, 3))[c("label","TB")],    row.names = FALSE)

## ── Assemble (A | B) / (C | D), shared legend ───────────────────────────────
# One shared legend: keep it on pA only, drop it on the rest, and route the
# single collected legend into a full-width guide_area() at the bottom.
pA <- pA + theme(legend.direction = "horizontal")
pB <- pB + theme(legend.position = "none")
pC <- pC + theme(legend.position = "none")
pD <- pD + theme(legend.position = "none")

fig2 <- pA + pB + pC + pD + guide_area() +
  plot_layout(design = "AB\nCD\nEE", heights = c(1, 1, 0.14), guides = "collect") +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", ""))) &
  theme(plot.tag = element_text(face = "bold", size = 14 * TXT))

ggsave(file.path(OUT, "Figure2_panels_ABCD.pdf"), fig2, width = 13, height = 9)
ggsave(file.path(OUT, "Figure2_panels_ABCD.png"), fig2, width = 13, height = 9, dpi = DPI)
message("Saved Figure2_panels_ABCD.{pdf,png} at ", DPI, " dpi")

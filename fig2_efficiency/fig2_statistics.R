## fig2_efficiency/fig2_statistics.R
## Prints every value the manuscript reports for Figure 2 (NICHESv2 vs NICHESv1
## efficiency), computed from the HPC benchmark table, each labeled with where it
## appears. Makes no plots.
## Input: fig2_efficiency/hpc/benchmark_results.csv (NICHESv2 0.0.9000, NICHES 1.2.4).
## Memory is reported by gc() in MiB, so GB below means GiB (1024^3 bytes).

source("config/paths.R")
suppressMessages(library(data.table))
BENCH <- "fig2_efficiency/hpc/benchmark_results.csv"
b <- fread(BENCH)
N_ATLAS <- 330317

## ---- largest size both tools completed (600 µm crop) -------------------------
big <- b[crop_hw == max(crop_hw[tool == "NICHESv1"])]
v1  <- big[tool == "NICHESv1"]
v2  <- function(k) big[tool == "NICHESv2" & n_cores == k]
cat("\n== Figure 2 ==\n\n")
say("Results, Fig. 2 paragraph 1", "dataset size range (cells)",
    sprintf("%s to %s", format(min(b$n_cells), big.mark = ","), format(max(b[tool == "NICHESv1", n_cells]), big.mark = ",")))
say("Results, Fig. 2 paragraph 1", "runtime at largest size, NICHESv2 4 cores vs NICHESv1 (s)",
    sprintf("%.0f vs %s", v2(4)$time_sec, format(round(v1$time_sec), big.mark = ",")))
say("Results, Fig. 2 paragraph 1", "speed-up, 4 cores",            sprintf("%.1f-fold", v1$time_sec / v2(4)$time_sec))
say("Results, Fig. 2 paragraph 1", "speed-up, 1 core",             sprintf("%.1f-fold", v1$time_sec / v2(1)$time_sec))
say("Results, Fig. 2 paragraph 1", "peak memory, NICHESv2 1 core vs NICHESv1 (GB)",
    sprintf("%.0f vs %.0f", v2(1)$mem_mb / 1024, v1$mem_mb / 1024))
say("Results, Fig. 2 paragraph 1", "memory reduction",             sprintf("%.1f-fold", v1$mem_mb / v2(1)$mem_mb))
say("Results, Fig. 2 paragraph 1", "largest size NICHESv1 completed (cells)", format(v1$n_cells, big.mark = ","))

## ---- power-law fits (OLS on log-log), projected to the full atlas -------------
fit <- function(d, y, last = NULL) {
  d <- d[order(n_cells)]; if (!is.null(last)) d <- tail(d, last)
  m <- lm(log(d[[y]]) ~ log(d$n_cells))
  list(k = unname(coef(m)[2]), r2 = summary(m)$r.squared,
       proj = exp(unname(coef(m)[1]) + unname(coef(m)[2]) * log(N_ATLAS)))
}
sets <- list(v1 = b[tool == "NICHESv1"], c1 = b[tool == "NICHESv2" & n_cores == 1],
             c2 = b[tool == "NICHESv2" & n_cores == 2], c4 = b[tool == "NICHESv2" & n_cores == 4])
tf <- lapply(sets, fit, y = "time_sec"); mf <- lapply(sets, fit, y = "mem_mb")
say("Results, Fig. 2 paragraph 2", "runtime exponent, NICHESv1 vs NICHESv2 1 core",
    sprintf("n^%.1f vs n^%.1f", tf$v1$k, tf$c1$k))
say("Results, Fig. 2 paragraph 2", "memory exponent, NICHESv1 vs NICHESv2 1 core",
    sprintf("n^%.1f vs n^%.1f", mf$v1$k, mf$c1$k))
say("Results, Fig. 2 paragraph 2", "projected NICHESv1 at 330,317 cells",
    sprintf("%.1f h, %.1f TB", tf$v1$proj / 3600, mf$v1$proj / 1024^2))
say("Results, Fig. 2 paragraph 2", "projected NICHESv2 runtime, 1 and 4 cores",
    sprintf("%.0f and %.0f min", tf$c1$proj / 60, tf$c4$proj / 60))
say("Results, Fig. 2 paragraph 2", "projected NICHESv2 memory, 1 core", sprintf("%.0f GB", mf$c1$proj / 1024))
m4 <- fit(sets$c1, "mem_mb", last = 4); m4v1 <- fit(sets$v1, "mem_mb", last = 4)
say("Results + Methods (four largest)", "NICHESv2 1 core memory fit", sprintf("n^%.2f, %.0f GB", m4$k, m4$proj / 1024))
say("Methods, Benchmarking (four largest)", "NICHESv1 memory fit", sprintf("n^%.2f, %.1f TB", m4v1$k, m4v1$proj / 1024^2))
say("Methods, Benchmarking", "runtime fit R², lowest", sprintf("%.3f", min(sapply(tf, `[[`, "r2"))))
say("Methods, Benchmarking", "memory fit R², range",
    sprintf("%.2f to %.2f", min(sapply(mf, `[[`, "r2")), max(sapply(mf, `[[`, "r2"))))
say("Results, Fig. 2 paragraph 3", "one dense 158,690 x 158,690 double matrix",
    sprintf("%.0f GB", v1$n_cells^2 * 8 / 1024^3))
cat("\n")

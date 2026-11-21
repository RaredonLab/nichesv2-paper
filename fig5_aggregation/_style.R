## fig5_aggregation/_style.R
## Shared style for the Fig. 5 panels and Figs. S4, S5 (sourced by each script).
## Okabe-Ito colors: vermillion = outgoing / sending, bluish green = incoming /
## receiving. viridis is kept for in-situ signal (Fig. 5C maps). Panels have no
## titles or axis titles (added in Illustrator), pure black text and lines.
suppressMessages({library(ggplot2)})

COL_OUT <- "#D55E00"   # vermillion   = outgoing / sending
COL_IN  <- "#009E73"   # bluish green = incoming / receiving
## the five edge categories of Fig. 5C
CAT_COLS <- c(out            = COL_OUT,     # focal cell sends
              `in`           = COL_IN,      # focal cell receives
              cross          = "#56B4E9",   # between two neighbors
              self.autocrine = "#CC79A7",   # focal cell to itself
              other.autocrine= "#E69F00")   # a neighbor to itself

INK <- "#000000"
FINAL_DIR <- block_dir("fig5_aggregation", "panels")
pure_theme <- function(base_size = 14) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(plot.title       = element_blank(),
          plot.subtitle    = element_blank(),
          axis.title       = element_blank(),
          axis.text        = element_text(colour = INK, size = base_size),
          axis.line        = element_line(colour = INK, linewidth = 0.6),
          axis.ticks       = element_line(colour = INK, linewidth = 0.6),
          axis.ticks.length= unit(0.18, "lines"),
          legend.title     = element_blank(),
          legend.text      = element_text(colour = INK, size = base_size),
          legend.key.size  = unit(1.1, "lines"),
          legend.background= element_blank(),
          plot.background  = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.margin      = margin(6, 8, 6, 6))
}
save_final <- function(p, name, w, h, dpi = 600) {
  f <- file.path(FINAL_DIR, paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = dpi, bg = "white")
  message(sprintf("  panel -> %s (%.1f x %.1f in @ %d dpi)", basename(f), w, h, dpi))
  invisible(f)
}

## fig3_scoring/fig3E_i_ii_sender_violins.R
## Fig. 3E(i, ii): with one sending cell type fixed, does the scoring setting
## change which receiving cell types look like its strongest partners?
## Uses every edge of the two senders (no sampling), extracted by
## 01_extract_scores.R. x-axis = log2(edge score / that LRM's median score over
## all its edges in the atlas), so 0 is a typical edge of the LRM and +1 twice
## that. For each sender, six receivers are shown: the three with the largest and
## the three with the smallest raw-vs-norm median shift, among receivers with
## >= 1,000 edges. Doublet and low-count classes are not shown as receivers.
##   (i)  Activated-Mesothelium   (ii) Transitional-Macrophage
## Input : fig3_scoring/data/panelE_sender_edges.parquet
## Output: fig3_scoring/panels/panelE_violins_<sender>.png (and panels_annotated/)
## Time  : about 1 minute

source("config/paths.R")
suppressMessages({library(data.table); library(arrow); library(ggplot2)})
setDTthreads(6)

data.dir  <- block_dir("fig3_scoring", "data")              # from 01_extract_scores.R
ann.dir   <- block_dir("fig3_scoring", "panels_annotated")  # same panels with titles and axis titles
final.dir <- block_dir("fig3_scoring", "panels")            # panels as placed in the figure
cache    <- file.path(data.dir, "panelE_sender_edges.parquet")

SENDERS        <- c("Activated-Mesothelium", "Transitional-Macrophage")
MIN_PAIR_EDGES <- 1000L
SHOW_N         <- 3L    # receivers per gap-extreme (2 x SHOW_N shown)

## Okabe-Ito colourblind-safe pair. Red and green are the worst possible
## combination for deuteranopia/protanopia (~8% of men); bluish-green and
## vermillion read as green and red while remaining distinguishable.
GREEN <- "#009E73"   # norm x product
RED   <- "#D55E00"   # raw  x product
INK   <- "#1a1a17"

if (!file.exists(cache)) stop("Run fig3_scoring/01_extract_scores.R first.", call. = FALSE)
ed <- as.data.table(read_parquet(cache))
message(sprintf("[fig3E i,ii] %s edges (ALL edges, no sampling) across %d interactions",
                format(nrow(ed), big.mark = ","), uniqueN(ed$LRM)))

## SCALING: log2(score / that interaction's median score).
## A linear 0-1 scaling was tried first (score / interaction maximum) and
## fails here: raw scores are the product of two integer counts and so are
## extremely heavy-tailed, putting every receiver's median at ~0.001-0.004
## while normalised medians sit near 0.3. The between-mode gap (0.380) then
## dwarfs the within-mode differences between receivers (0.0028 under raw),
## and every raw ridge renders as the same spike at zero. Those receiver
## differences are real but MULTIPLICATIVE -- 3.7-fold across receivers under
## raw -- which a linear axis at 0.001 cannot show. Dividing by the
## interaction's median rather than its maximum removes the outlier
## sensitivity, and log2 turns the multiplicative differences into visible
## additive ones. Zero means "the typical edge of this interaction", +1 means
## twice it.
ed <- ed[raw > 0 & norm > 0 & raw_med > 0 & norm_med > 0]
ed[, `:=`(raw = log2(raw / raw_med), norm = log2(norm / norm_med))]

## Exclude segmentation-doublet and low-count QC classes as RECEIVERS to be
## displayed. They are expert-annotated (doublets) or QC artifacts
## (LowCount-*), so they cannot anchor a demonstration -- and LowCount-Endo
## in particular showed a huge spurious norm gain (normalisation amplifying
## near-empty cells), which is a real caveat but not the point of this panel.
## The senders are already curated (both are genuine biological populations).
is_excluded <- function(v) grepl("Doublet|LowCount|Low-Count", v)
ed_disp <- ed[!is_excluded(r.type)]

base_theme <- theme_minimal(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid       = element_blank(),
        axis.line        = element_line(colour = "black", linewidth = 0.35),
        axis.ticks       = element_line(colour = "black", linewidth = 0.35),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.title       = element_text(size = 9, face = "plain"),
        axis.text.y      = element_text(size = 7, lineheight = 0.95),
        legend.title     = element_blank(),
        legend.position  = "top",
        legend.key.size  = unit(0.65, "lines"),
        legend.text      = element_text(size = 8))

for (SEND in SENDERS) {
  sub <- ed_disp[s.type == SEND]
  if (!nrow(sub)) next
  per <- sub[, .(n = .N, med_raw = median(raw), med_norm = median(norm)), by = r.type]
  per <- per[n >= MIN_PAIR_EDGES]
  if (nrow(per) < 3) { message(sprintf("[fig3E i,ii] %s: too few receivers, skipped", SEND)); next }
  per[, gap := med_norm - med_raw]
  ## show the SHOW_N largest and SHOW_N smallest gaps, so a sender whose
  ## effect reverses across receivers (raw over-scores some, under-scores
  ## others) shows both ends rather than one sign only.
  setorder(per, gap)
  sel <- rbind(head(per, SHOW_N), tail(per, SHOW_N))
  sel <- unique(sel, by = "r.type")[order(gap)]
  message(sprintf("\n[fig3E i,ii] %s -- %d receivers with n>=%s, %d shown (extremes of gap)",
                  SEND, nrow(per), format(MIN_PAIR_EDGES, big.mark = ","), nrow(sel)))
  print(sel[, .(r.type, n, med_raw = round(med_raw,3), med_norm = round(med_norm,3),
                gap = round(gap,3))])

  ## n on its own line beneath the cell-type name
  sel[, lab := sprintf("%s\n(n = %s)", r.type, format(n, big.mark = ","))]
  labmap <- setNames(sel$lab, sel$r.type)

  long <- melt(sub[r.type %in% sel$r.type], id.vars = "r.type",
               measure.vars = c("raw","norm"), variable.name = "mode",
               value.name = "scaled")
  long[, mode := factor(mode, levels = c("raw","norm"),
                        labels = c("raw x product", "norm x product"))]
  long[, lab := factor(labmap[r.type], levels = labmap[sel$r.type])]
  meds <- long[, .(m = median(scaled)), by = .(lab, mode)]

  ## Paired horizontal violins, two per receiver (raw above norm), each a
  ## FULL symmetric density -- not ridgelines. Read left to right on the log2
  ## axis. scale = "width" is acceptable here (unlike the flat percentile
  ## version) because the log2-scaled distributions have genuine, differing
  ## shape; "area" would shrink the sparse receivers to near-invisible.
  ## Spacing: the raw/norm pair is pulled TIGHT together (small dodge) while
  ## each violin is made thin (small width), so the fixed category slot reads
  ## as a wide gap BETWEEN cell types and a narrow gap WITHIN each pair.
  DODGE <- 0.5
  p <- ggplot(long, aes(x = lab, y = scaled, fill = mode)) +
    geom_violin(position = position_dodge(DODGE), width = 0.42, scale = "width",
                colour = "white", linewidth = 0.18, alpha = 0.85, trim = TRUE) +
    geom_point(data = meds, aes(x = lab, y = m, group = mode),
               position = position_dodge(DODGE), size = 0.7, colour = INK,
               inherit.aes = FALSE) +
    scale_fill_manual(values = c("raw x product" = RED, "norm x product" = GREEN)) +
    scale_y_continuous(breaks = seq(-4, 4, 2)) +
    coord_flip(ylim = c(-4, 4)) +
    labs(title = sprintf("Sending cell type: %s", SEND),
         x = NULL, y = expression(log[2]~"(edge score / interaction median)")) +
    base_theme
  h  <- max(3.0, 0.46 * nrow(sel) + 1.4)
  fn <- sprintf("panelE_violins_%s.png", gsub("[^A-Za-z0-9]", "", SEND))

  ## labelled reference copy (title + axis titles), to read while finishing
  ## the publication version in Illustrator
  ggsave(file.path(ann.dir, fn), p, width = 6.0, height = h, dpi = 300, bg = "white")

  ## PUBLICATION version: same design, formatting only. 1.5x taller; no plot
  ## title and no score-axis title (those are added in Illustrator); the
  ## score-axis SCALE is kept; cell-type labels and the raw/norm legend are
  ## kept and enlarged.
  p_final <- p + labs(title = NULL, y = NULL) +
    theme(plot.title      = element_blank(),
          axis.text.y     = element_text(size = 13, colour = "black", lineheight = 0.95),
          axis.text.x     = element_text(size = 14, colour = "black"),
          legend.text     = element_text(size = 13),
          legend.key.size = unit(1.1, "lines"),
          plot.margin     = margin(6, 10, 6, 6))
  ggsave(file.path(final.dir, fn), p_final,
         width = 6.6, height = 1.5 * h, dpi = 300, bg = "white")
}

message("\n[fig3E i,ii] done.")

## fig4_tool_comparison/05_extract_nichesv2.R
## The NICHESv2 quantities that can be compared with CytoSignal and COMMOT, for one
## section, from the raw x product edges (the setting used in Figs. 3 and 5):
##   receiver_scores.parquet  cell, ligand, receptor, score: the SUM of a receiver's
##                            incoming edge scores per LR pair (compare with the
##                            receiver scores of the other two tools; Fig. 4A, B)
##   edges.parquet            every edge of the section with its sender and receiver
##                            types and coordinates (Fig. 4C). Autocrine edges are
##                            left out, so "incoming" means from a neighbor.
## Input : shared/edges_raw_product.parquet; data/inputs/<section>/barcodes.tsv
## Output: fig4_tool_comparison/data/nichesv2/<section>/{receiver_scores,edges}.parquet, run_info.json
## Usage : Rscript fig4_tool_comparison/05_extract_nichesv2.R [section]
## Time  : about 10 seconds

source("config/paths.R")
suppressMessages({
  library(arrow)
  library(dplyr)
  library(jsonlite)
})

args    <- commandArgs(TRUE)
section <- if (length(args) >= 1) args[1] else "PNX7_F1_Ad"
.log <- function(...) message(paste0(...))

in.dir  <- block_dir("fig4_tool_comparison", "data", "inputs", section)
out.dir <- block_dir("fig4_tool_comparison", "data", "nichesv2", section)

bc <- readLines(file.path(in.dir, "barcodes.tsv"))
.log("NICHESv2 extract :: section ", section, " (", length(bc), " cells)")

t0 <- proc.time()["elapsed"]

## Filter the edge table to this section. Edges never cross sections, but we guard
## on both endpoints. Drop autocrine self-loops (is_autocrine) for the comparison.
ds <- open_dataset(edges_parquet("raw_product"))
edges <- ds %>%
  filter(receiving_cell %in% bc, sending_cell %in% bc, is_autocrine == FALSE) %>%
  select(sending_cell, receiving_cell, sending_type, receiving_type,
         ligand, receptor, score, x1, y1, x2, y2) %>%
  collect() %>%
  ## arrow returns filtered rows in a different order on each run, so fix the order.
  ## Fig. 4C draws edges sorted by score, and the order of tied edges follows this one.
  arrange(sending_cell, receiving_cell, ligand, receptor)
.log("  ", nrow(edges), " non-autocrine edges in section")

## Per-receiver aggregate: sum of incoming edge scores per (receiver, LRM).
receiver <- edges %>%
  group_by(receiving_cell, ligand, receptor) %>%
  summarise(score = sum(score), .groups = "drop") %>%
  rename(cell = receiving_cell) %>%
  filter(score > 0)

write_parquet(receiver, file.path(out.dir, "receiver_scores.parquet"))
write_parquet(edges,    file.path(out.dir, "edges.parquet"))

t.run <- unname(proc.time()["elapsed"] - t0)
info <- list(
  section = section, n_cells = length(bc),
  n_edges_nonautocrine = nrow(edges),
  n_receiver_rows = nrow(receiver),
  source = basename(edges_parquet("raw_product")),
  run_seconds = round(t.run, 1)
)
write_json(info, file.path(out.dir, "run_info.json"), auto_unbox = TRUE, pretty = TRUE)
.log("  done in ", round(t.run, 1), "s; ", nrow(receiver), " receiver rows")

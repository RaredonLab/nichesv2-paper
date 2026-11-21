## fig4_tool_comparison/_scriabin_core.R
## Loads Scriabin's own GenerateCCIM() from its source code, without installing the
## package. Scriabin's package dependencies (WGCNA, factoextra, nichenetr, Cairo,
## Bioconductor) are needed only for features not used here and did not install on
## the machine used for the paper. The scoring is Scriabin's code; only the small
## metadata helper MapMetaData() is replaced by a base-R version below.
## The source is fetched once from GitHub at a fixed commit (needs git and internet):
##   https://github.com/BlishLab/scriabin, commit bce695b (10 September 2024)
## into <DATA_DIR>/fig4_tool_comparison/scriabin_src/.

SCRIABIN_COMMIT <- "bce695bd598e2e2d37e51d983dca2a29d5ef61c7"

suppressMessages({
  library(Seurat); library(Matrix); library(dplyr); library(pbapply); library(tibble)
})

`%notin%` <- Negate(`%in%`)   # scriabin helper used inside GenerateCCIM

## Base-R reimplementation of scriabin's MapMetaData -- pure metadata glue (maps
## sender/receiver identity + parent meta onto the CCIM object). NOT scoring, so
## reimplementing it avoids the scriabin::mapvalues / stringr::word namespace
## calls while leaving GenerateCCIM's actual scoring untouched.
.map_ccim_meta <- function(ccim_seu, seu, columns_map = NULL) {
  if (is.null(columns_map)) columns_map <- colnames(seu@meta.data)
  parts <- strsplit(colnames(ccim_seu), "=", fixed = TRUE)
  ccim_seu$sender   <- vapply(parts, function(p) p[1], character(1))
  ccim_seu$receiver <- vapply(parts, function(p) p[2], character(1))
  is <- match(ccim_seu$sender,   colnames(seu))
  ir <- match(ccim_seu$receiver, colnames(seu))
  for (col in columns_map) {
    ccim_seu@meta.data[[paste0("sender_",   col)]] <- seu@meta.data[[col]][is]
    ccim_seu@meta.data[[paste0("receiver_", col)]] <- seu@meta.data[[col]][ir]
  }
  ccim_seu
}

load_scriabin_core <- function(src = file.path(DATA_DIR, "fig4_tool_comparison", "scriabin_src")) {
  if (!file.exists(file.path(src, "R", "interaction_graph.R"))) {
    message("Fetching Scriabin source (commit ", substr(SCRIABIN_COMMIT, 1, 7), ") into ", src)
    stopifnot(system2("git", c("clone", "--quiet", "https://github.com/BlishLab/scriabin.git", shQuote(src))) == 0,
              system2("git", c("-C", shQuote(src), "checkout", "--quiet", SCRIABIN_COMMIT)) == 0)
  }
  source(file.path(src, "R", "interaction_graph.R"), local = FALSE)
  stopifnot(exists("GenerateCCIM"))
  ## Shadow Scriabin's MapMetaData with the base-R version, so GenerateCCIM's
  ## unqualified MapMetaData() call resolves to it.
  assign("MapMetaData", .map_ccim_meta, envir = .GlobalEnv)
  invisible(src)
}

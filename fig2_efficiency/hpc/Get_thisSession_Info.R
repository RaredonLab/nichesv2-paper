# Get_thisSession_Info.R
# Collects HPC / local session information and writes it to a timestamped text
# file in the same directory as this script.

# ── Collect system fields ─────────────────────────────────────────────────────

sys_cmd <- function(cmd) {
  out <- tryCatch(system(cmd, intern = TRUE, ignore.stderr = TRUE),
                  error   = function(e) character(0),
                  warning = function(w) suppressWarnings(system(cmd, intern = TRUE)))
  if (length(out) == 0) "<not available>" else paste(out, collapse = "\n  ")
}

cpu_info  <- sys_cmd("lscpu | grep -E 'Model name|Socket|Core.s. per socket|^CPU.s.:'")
mem_total <- sys_cmd("cat /proc/meminfo | grep MemTotal")
node_name <- Sys.info()[["nodename"]]

slurm <- list(
  job_id     = Sys.getenv("SLURM_JOB_ID",        unset = "<not in SLURM>"),
  alloc_cpus = Sys.getenv("SLURM_CPUS_ON_NODE",   unset = "<not in SLURM>"),
  mem_node   = Sys.getenv("SLURM_MEM_PER_NODE",   unset = "<not in SLURM>"),
  nodelist   = Sys.getenv("SLURM_JOB_NODELIST",   unset = "<not in SLURM>"),
  partition  = Sys.getenv("SLURM_JOB_PARTITION",  unset = "<not in SLURM>"),
  account    = Sys.getenv("SLURM_JOB_ACCOUNT",    unset = "<not in SLURM>")
)

# ── Assemble output lines ─────────────────────────────────────────────────────

lines <- c(
  "════════════════════════════════════════════════════════════",
  "  NICHESv2 Benchmarking — HPC Session Info",
  paste0("  Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "════════════════════════════════════════════════════════════",
  "",
  "── Hardware ─────────────────────────────────────────────────",
  paste0("Node:      ", node_name),
  paste0("CPU:\n  ", cpu_info),
  paste0("RAM:       ", mem_total),
  "",
  "── SLURM allocation ─────────────────────────────────────────",
  paste0("Job ID:        ", slurm$job_id),
  paste0("Node list:     ", slurm$nodelist),
  paste0("Alloc. cores:  ", slurm$alloc_cpus),
  paste0("Mem per node:  ", slurm$mem_node, " MB"),
  paste0("Partition:     ", slurm$partition),
  paste0("Account:       ", slurm$account),
  "",
  "── R session ────────────────────────────────────────────────",
  capture.output(sessionInfo()),
  "",
  "════════════════════════════════════════════════════════════"
)

# ── Write file ────────────────────────────────────────────────────────────────

script_dir <- tryCatch(
  dirname(normalizePath(sys.frame(0)$ofile, mustWork = FALSE)),
  error = function(e) getwd()   # fallback when sourced interactively
)

timestamp  <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_file   <- file.path(script_dir, paste0("hpc_session_info_", timestamp, ".txt"))

writeLines(lines, out_file)
message("Session info saved to: ", out_file)

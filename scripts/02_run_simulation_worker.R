# Run one simulation scenario
# Archived S2_Dropout label denotes extra class-specific mortality hazard multipliers.
# Usage: Rscript scripts/02_run_simulation_worker.R <S1|S2|S3|S4> <n> [B]
# n: 100, 200, 500 or 1000; B defaults to 120

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript phase3_worker.R <scenario S1|S2|S3|S4> <n> [B]")
}

scenario_arg <- args[1]
n_arg        <- as.integer(args[2])
B_arg        <- if (length(args) >= 3) as.integer(args[3]) else 120L

scenario_map <- list(
  S1 = list(phi=0.00, informative_dropout=FALSE, label="S1_Baseline"),
  S2 = list(phi=0.00, informative_dropout=TRUE,  label="S2_Dropout"),
  S3 = list(phi=0.30, informative_dropout=FALSE, label="S3_Intensity"),
  S4 = list(phi=0.30, informative_dropout=TRUE,  label="S4_Both")
)

if (!scenario_arg %in% names(scenario_map))
  stop("scenario must be one of: S1 S2 S3 S4")

sc <- scenario_map[[scenario_arg]]

cat("================================================================\n")
cat(sprintf(" PHASE 3 WORKER: %s | n=%d | B=%d\n", sc$label, n_arg, B_arg))
cat(" Start:", format(Sys.time()), "\n")
cat("================================================================\n")

source("R/core_functions.R")

size_index_map <- c(`100`=1L, `200`=2L, `500`=3L, `1000`=4L)
scenario_index <- match(scenario_arg, names(scenario_map))
size_index     <- size_index_map[as.character(n_arg)]
if (is.na(size_index))
  stop("n must be one of: 100 200 500 1000")

# Use different seeds for each scenario and sample size

unique_base_seed <- 1000000L + scenario_index*100000L + size_index*10000L

run_block(scenario_label = sc$label,
          phi                  = sc$phi,
          informative_dropout  = sc$informative_dropout,
          n                    = n_arg,
          B                    = B_arg,
          base_seed            = unique_base_seed,
          out_dir              = "reproduced/simulation")

cat("\nWorker finished:", format(Sys.time()), "\n")

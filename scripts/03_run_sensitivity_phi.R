# Sensitivity analysis for larger phi values
# Run: Rscript scripts/03_run_sensitivity_phi.R <phi> <n> <B>

source("R/core_functions.R")

# Read arguments

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript phase3_sensitivity_phi.R <phi> <n> <B>\n",
       "Example: Rscript phase3_sensitivity_phi.R 0.60 1000 60")
}

PHI     <- as.numeric(args[1])
N       <- as.integer(args[2])
B       <- as.integer(args[3])

# Check phi values

valid_phis <- c(0.60, 1.00, 1.50)
if (!any(abs(PHI - valid_phis) < 0.001)) {
  stop(sprintf("phi=%.2f is not one of the planned sensitivity values (0.60, 1.00, 1.50).\n",
               PHI),
       "If you want to add a new phi value, edit valid_phis in this script first.")
}

# Set output directory

phi_label     <- gsub("\\.", "", sprintf("phi%04.0f", PHI*100))
scenario_label <- sprintf("S3_Intensity_%s", phi_label)
out_dir        <- "reproduced/sensitivity"

cat(sprintf("\n================================================================\n"))
cat(sprintf(" SENSITIVITY ANALYSIS: phi=%.2f | n=%d | B=%d\n", PHI, N, B))
cat(sprintf(" Scenario: %s\n", scenario_label))
cat(sprintf(" Output: %s/%s_n%d/\n", out_dir, scenario_label, N))
cat(sprintf("================================================================\n\n"))

# Separate seeds from the main simulation

phi_index  <- which(abs(valid_phis - PHI) < 0.001)
size_index <- switch(as.character(N), "200"=2L, "500"=3L, "1000"=4L,
                     stop("n must be 200, 500, or 1000 for this sensitivity analysis"))
base_seed  <- 9000000L + phi_index * 100000L + size_index * 10000L

cat(sprintf("Base seed: %d\n\n", base_seed))

# Run simulation block

run_block(
  scenario_label      = scenario_label,
  phi                 = PHI,
  informative_dropout = FALSE,
  n                   = N,
  B                   = B,
  base_seed           = base_seed,
  out_dir             = out_dir
)

# Summarise JLCMM simulation results (supplementary analysis)
# Original archived ADEMP values are verified by scripts/reproduce_ademp_public.R.
# This script writes only to reproduced/ and never replaces archived files.

library(tidyverse)

# Use saved generating parameters

source("R/reference_values.R")

scenarios <- c("S1_Baseline","S2_Dropout","S3_Intensity","S4_Both")
sizes     <- c(100,200,500,1000)

# Check saved fitting results are from the gridsearch version

check_block_provenance <- function(path, block_id) {
  hdr <- tryCatch(names(read.csv(path, nrows=0)), error=function(e) character(0))
  if (!"jlcmm_degenerate" %in% hdr) {
    msg <- paste0(
      "\n\nBLOCK ", block_id, " lacks the jlcmm_degenerate column: ", path, "\n",
      "The archived analysis requires this column to apply the rare-class\n",
      "proportion diagnostic. The fitting provenance of this file cannot\n",
      "be established from the missing column alone. Check the matching\n",
      "simulation workflow in scripts/02_run_simulation_worker.R and\n",
      "R/core_functions.R before combining results from different runs.\n"
    )
    stop(msg, call.=FALSE)
  }
}

# Load simulation results

cat("Step 1: Loading all available block results...\n\n")

all_results <- list()
status_table <- data.frame()

for (sc in scenarios) {
  for (n in sizes) {
    block_id <- sprintf("%s_n%d", sc, n)
    path <- file.path("results/replicates/main", block_id, "results.csv")
    if (file.exists(path)) {
      check_block_provenance(path, block_id)
      df <- read.csv(path)
      all_results[[block_id]] <- df
      status_table <- bind_rows(status_table, data.frame(
        block=block_id, scenario=sc, n=n,
        reps_done=nrow(df), reps_target=120,
        pct_complete=round(nrow(df)/120*100,1)
      ))
    } else {
      status_table <- bind_rows(status_table, data.frame(
        block=block_id, scenario=sc, n=n,
        reps_done=0, reps_target=120, pct_complete=0
      ))
    }
  }
}

cat("=== BLOCK COMPLETION STATUS ===\n")
print(status_table, row.names=FALSE)

incomplete <- status_table %>% filter(pct_complete < 100)
if (nrow(incomplete) > 0) {
  cat(sprintf("\n%d of %d blocks incomplete. Analysis below uses available reps only.\n",
              nrow(incomplete), nrow(status_table)))
}

if (length(all_results) == 0) {
  cat("\nNo results found yet. Run scripts/02_run_simulation_worker.R first (required calibration inputs are not public).\n")
  quit(save="no")
}

combined <- bind_rows(all_results)
cat(sprintf("\nTotal replicates loaded: %d\n\n", nrow(combined)))

# Calculate performance by scenario and sample size

cat("Step 2: Computing ADEMP performance measures...\n\n")

# Use all replicates for convergence; unflagged fits for ARI and bias

conv_degen_stats <- combined %>%
  group_by(scenario, n) %>%
  summarise(
    B_total              = n(),
    conv_rate            = mean(jlcmm_conv==1, na.rm=TRUE),
    n_converged          = sum(jlcmm_conv==1, na.rm=TRUE),
    conv_rate_MCSE       = sqrt(conv_rate*(1-conv_rate)/B_total),
    n_degenerate         = sum(jlcmm_conv==1 & jlcmm_degenerate==TRUE, na.rm=TRUE),
    degenerate_rate      = if_else(n_converged>0, n_degenerate/n_converged, NA_real_),
    degenerate_rate_MCSE = if_else(n_converged>0,
                                    sqrt(degenerate_rate*(1-degenerate_rate)/n_converged),
                                    NA_real_),
    n_valid              = n_converged - n_degenerate,
    valid_rate           = n_valid / B_total,
    .groups = "drop"
  )

valid_only <- combined %>%
  filter(jlcmm_conv==1 & !is.na(jlcmm_degenerate) & jlcmm_degenerate==FALSE)

perf_valid <- valid_only %>%
  group_by(scenario, n) %>%
  summarise(
    n_valid_fits      = n(),
    marginal_bias     = mean(jlcmm_marginal_bias, na.rm=TRUE),
    marginal_rel_bias = marginal_bias / abs(TRUE_MARGINAL) * 100,
    marginal_empSE    = sd(jlcmm_marginal_bias, na.rm=TRUE),
    marginal_MCSE     = marginal_empSE / sqrt(n_valid_fits),
    class1_bias     = mean(jlcmm_class1_bias, na.rm=TRUE),
    class1_rel_bias = class1_bias / abs(TRUE_SLOPES[1]) * 100,
    class1_MCSE     = sd(jlcmm_class1_bias, na.rm=TRUE) / sqrt(n_valid_fits),
    class2_bias     = mean(jlcmm_class2_bias, na.rm=TRUE),
    class2_rel_bias = class2_bias / abs(TRUE_SLOPES[2]) * 100,
    class2_MCSE     = sd(jlcmm_class2_bias, na.rm=TRUE) / sqrt(n_valid_fits),
    class3_bias     = mean(jlcmm_class3_bias, na.rm=TRUE),
    class3_rel_bias = class3_bias / abs(TRUE_SLOPES[3]) * 100,
    class3_MCSE     = sd(jlcmm_class3_bias, na.rm=TRUE) / sqrt(n_valid_fits),
    mean_ARI           = mean(ari, na.rm=TRUE),
    ARI_MCSE           = sd(ari, na.rm=TRUE) / sqrt(n_valid_fits),
    mean_obs_class_cor = mean(obs_class_cor, na.rm=TRUE),
    label_switch_rate  = mean(label_switched, na.rm=TRUE),
    naive_conv_rate    = mean(naive_conv==1, na.rm=TRUE),
    naive_bias         = mean(naive_bias, na.rm=TRUE),
    naive_empSE        = sd(naive_bias, na.rm=TRUE),
    naive_MCSE         = naive_empSE / sqrt(sum(naive_conv==1, na.rm=TRUE)),
    .groups = "drop"
  )

perf <- left_join(conv_degen_stats, perf_valid, by=c("scenario","n")) %>%
  arrange(scenario, n)

cat("=== FULL PERFORMANCE TABLE ===\n")
print(as.data.frame(perf), row.names=FALSE)

dir.create("reproduced", showWarnings=FALSE, recursive=TRUE)
write.csv(perf, "reproduced/analysis_summary.csv", row.names=FALSE)
cat("\nSaved: reproduced/analysis_summary.csv\n\n")

# Compare main scenarios S1 through S4

cat("Step 3: Key scenario comparison (primary research question)...\n\n")

key_compare <- perf %>%
  select(scenario, n, conv_rate, conv_rate_MCSE, degenerate_rate, degenerate_rate_MCSE,
         marginal_bias, marginal_MCSE, mean_ARI, ARI_MCSE) %>%
  pivot_wider(names_from=scenario,
              values_from=c(conv_rate, conv_rate_MCSE, degenerate_rate, degenerate_rate_MCSE,
                             marginal_bias, marginal_MCSE, mean_ARI, ARI_MCSE))

cat("=== MARGINAL SLOPE BIAS BY SCENARIO ===\n")
bias_compare <- perf %>%
  select(scenario, n, marginal_bias, marginal_MCSE) %>%
  pivot_wider(names_from=scenario, values_from=c(marginal_bias, marginal_MCSE))
print(as.data.frame(bias_compare), row.names=FALSE)

cat("\n=== SCENARIO COMPARISONS ===\n")
cat("S1 vs S3 and S2 vs S4: additional dependence of HbA1c recording on the\n")
cat("underlying HbA1c trajectory within each mortality setting.\n")
cat("S1 vs S2 and S3 vs S4: additional class-specific mortality-hazard\n")
cat("multipliers within each observation setting. All scenarios have\n")
cat("class-specific Weibull survival. S2 is not a separate dropout model.\n")
cat("Slope bias and ARI are conditional on converged, unflagged JLCMM fits;\n")
cat("compare scenario differences alongside their MCSEs and valid-fit counts.\n\n")

cat("=== DEGENERACY RATE BY SCENARIO (among converged fits) ===\n")
degen_compare <- perf %>%
  select(scenario, n, n_converged, n_degenerate, degenerate_rate, degenerate_rate_MCSE) %>%
  pivot_wider(names_from=scenario, values_from=c(n_converged, n_degenerate,
                                                   degenerate_rate, degenerate_rate_MCSE))
print(as.data.frame(degen_compare), row.names=FALSE)

cat("\nRare-class proportion distortion is flagged among converged fits when\n")
cat("the matched hard-assignment rare-class proportion falls outside 0.5 to\n")
cat("2 times its generating value. This flag does not by itself establish\n")
cat("individual rare-class misclassification or class collapse.\n\n")

cat("=== CLASSIFICATION PERFORMANCE BY SCENARIO ===\n")
ari_compare <- perf %>%
  select(scenario, n, mean_ARI, ARI_MCSE) %>%
  pivot_wider(names_from=scenario, values_from=c(mean_ARI, ARI_MCSE))
print(as.data.frame(ari_compare), row.names=FALSE)

cat("\nARI describes overall class agreement among converged, unflagged fits.\n")
cat("Small between-scenario differences should be interpreted in relation\n")
cat("to Monte Carlo uncertainty and differing numbers of valid fits.\n\n")

# Compare LME and JLCMM

cat("Step 4: Naive LME vs JLCMM bias comparison...\n\n")
naive_compare <- perf %>%
  select(scenario, n, naive_bias, marginal_bias) %>%
  mutate(jlcmm_advantage = abs(naive_bias) - abs(marginal_bias))
print(as.data.frame(naive_compare), row.names=FALSE)

cat("\nPositive jlcmm_advantage indicates smaller absolute marginal slope bias\n")
cat("for JLCMM than naive LME in the JLCMM valid-fit subset. This paired\n")
cat("descriptive comparison is not an all-replicate assessment of LME.\n\n")

cat("================================================================\n")
cat(" ANALYSIS COMPLETE:", format(Sys.time()), "\n")
cat("================================================================\n")
cat("Full table: reproduced/analysis_summary.csv\n")
cat("Re-run this script any time as more blocks complete.\n")

# Reproduce the saved ADEMP table from the simulation CSVs
# Run from the repository root: Rscript scripts/reproduce_ademp_public.R

source("R/reference_values.R")

scenarios <- c("S1_Baseline", "S2_Dropout", "S3_Intensity", "S4_Both")
sizes <- c(100L, 200L, 500L, 1000L)
out_dir <- "reproduced"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

mean_ok <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

sd_ok <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}

mcse <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x) / sqrt(length(x))
}

rows <- list()
recovery_rows <- list()
i <- 0L

for (sc in scenarios) {
  for (n in sizes) {
    i <- i + 1L
    path <- file.path("results", "replicates", "main", paste0(sc, "_n", n), "results.csv")
    if (!file.exists(path)) stop("Missing: ", path)
    x <- read.csv(path, stringsAsFactors=FALSE)

    needed <- c("scenario", "n", "rep_id", "class1_n", "class2_n", "class3_n",
                "jlcmm_conv", "jlcmm_degenerate", "ari", "jlcmm_marginal_bias",
                "jlcmm_class1_bias", "jlcmm_class2_bias", "jlcmm_class3_bias",
                "obs_class_cor", "label_switched", "naive_conv", "naive_bias")
    if (!all(needed %in% names(x))) stop("Missing columns in ", path)
    if (nrow(x) != 120L || !identical(sort(as.integer(x$rep_id)), 1:120))
      stop("Unexpected replicate IDs in ", path)
    if (any(x$scenario != sc | x$n != n)) stop("Wrong scenario or sample size in ", path)

    pre_fit <- pmin(x$class1_n, x$class2_n, x$class3_n) < 5
    converged <- !is.na(x$jlcmm_conv) & x$jlcmm_conv == 1L
    flagged <- converged & !is.na(x$jlcmm_degenerate) & x$jlcmm_degenerate
    valid <- converged & !is.na(x$jlcmm_degenerate) & !x$jlcmm_degenerate
    v <- x[valid, , drop=FALSE]

    B_total <- nrow(x)
    n_converged <- sum(converged)
    n_flagged <- sum(flagged)
    n_valid <- n_converged - n_flagged
    if (sum(valid) != n_valid) stop("Unclassified converged results in ", path)

    conv_rate <- n_converged / B_total
    flagged_rate <- if (n_converged > 0L) n_flagged / n_converged else NA_real_
    flagged_mcse <- if (n_converged > 0L)
      sqrt(flagged_rate * (1 - flagged_rate) / n_converged) else NA_real_

    marginal_bias <- mean_ok(v$jlcmm_marginal_bias)
    r <- data.frame(
      scenario=sc, n=n, B_total=B_total,
      conv_rate=conv_rate,
      n_converged=n_converged,
      conv_rate_MCSE=sqrt(conv_rate * (1 - conv_rate) / B_total),
      n_degenerate=n_flagged,
      degenerate_rate=flagged_rate,
      degenerate_rate_MCSE=flagged_mcse,
      n_valid=n_valid,
      valid_rate=n_valid / B_total,
      n_valid_fits=nrow(v),
      marginal_bias=marginal_bias,
      marginal_rel_bias=marginal_bias / abs(TRUE_MARGINAL) * 100,
      marginal_empSE=sd_ok(v$jlcmm_marginal_bias),
      marginal_MCSE=mcse(v$jlcmm_marginal_bias),
      class1_bias=mean_ok(v$jlcmm_class1_bias),
      class1_rel_bias=mean_ok(v$jlcmm_class1_bias) / abs(TRUE_SLOPES[1]) * 100,
      class1_MCSE=mcse(v$jlcmm_class1_bias),
      class2_bias=mean_ok(v$jlcmm_class2_bias),
      class2_rel_bias=mean_ok(v$jlcmm_class2_bias) / abs(TRUE_SLOPES[2]) * 100,
      class2_MCSE=mcse(v$jlcmm_class2_bias),
      class3_bias=mean_ok(v$jlcmm_class3_bias),
      class3_rel_bias=mean_ok(v$jlcmm_class3_bias) / abs(TRUE_SLOPES[3]) * 100,
      class3_MCSE=mcse(v$jlcmm_class3_bias),
      mean_ARI=mean_ok(v$ari),
      ARI_MCSE=mcse(v$ari),
      mean_obs_class_cor=mean_ok(v$obs_class_cor),
      label_switch_rate=mean_ok(v$label_switched),
      naive_conv_rate=mean_ok(v$naive_conv == 1L),
      naive_bias=mean_ok(v$naive_bias),
      naive_empSE=NA_real_,
      naive_MCSE=NA_real_
    )
    rows[[i]] <- r

    # Keep the original table's missing naive uncertainty columns
    # Corrected estimates are written separately below
    recovery_rows[[i]] <- data.frame(
      scenario=sc, n=n, replicates=B_total,
      excluded_pre_fit_lt5=sum(pre_fit),
      fit_attempts=sum(!pre_fit),
      not_converged_after_fit=sum(!pre_fit & !converged),
      converged=n_converged,
      flagged_among_converged=n_flagged,
      unflagged_converged=sum(valid),
      mean_ari_all_converged=mean_ok(x$ari[converged]),
      mean_ari_unflagged_converged=mean_ok(v$ari),
      naive_empSE_corrected=sd_ok(v$naive_bias),
      naive_MCSE_corrected=mcse(v$naive_bias)
    )
  }
}

perf <- do.call(rbind, rows)
recovery <- do.call(rbind, recovery_rows)
rownames(perf) <- NULL
rownames(recovery) <- NULL

# Check the archived ADEMP table
archive <- "results/summary/ademp_performance_table.csv"
if (!file.exists(archive)) stop("Missing archived ADEMP table: ", archive)
saved <- read.csv(archive, stringsAsFactors=FALSE)
if (!identical(names(saved), names(perf))) stop("ADEMP column names differ")
if (!identical(saved$scenario, perf$scenario) || !identical(saved$n, perf$n))
  stop("ADEMP row order differs")
for (nm in setdiff(names(perf), c("scenario", "n"))) {
  actual <- perf[[nm]]
  expected <- saved[[nm]]
  same_missing <- is.na(actual) & is.na(expected)
  same_numbers <- !is.na(actual) & !is.na(expected) &
    abs(actual - expected) <= (1e-10 + 1e-9 * abs(expected))
  if (!all(same_missing | same_numbers)) stop("Mismatch in: ", nm)
}

write.csv(perf, file.path(out_dir, "ademp_performance_table.csv"), row.names=FALSE)
write.csv(recovery, file.path(out_dir, "class_recovery_summary.csv"), row.names=FALSE)
write.csv(recovery[c("scenario", "n", "naive_empSE_corrected", "naive_MCSE_corrected")],
          file.path(out_dir, "naive_uncertainty_separate.csv"), row.names=FALSE)
cat("Checked 16 result files and ", sum(perf$B_total), " replicates.\n", sep="")
cat("Archived ADEMP table: all 33 columns match.\n")
cat("Outputs written to: ", out_dir, "\n", sep="")
cat("Note: original naive_empSE and naive_MCSE are NA in the archived table.\n")

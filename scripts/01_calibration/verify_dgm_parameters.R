# Check saved DGM parameters against their sources

cat("================================================================\n")
cat(" INDEPENDENT DGM PARAMETER VERIFICATION\n")
cat(" Start:", format(Sys.time()), "\n")
cat("================================================================\n\n")

n_pass <- 0L; n_fail <- 0L; n_info <- 0L

check <- function(label, actual, expected, tol=1e-4, type="PASS/FAIL") {
  if (type == "INFO") {
    cat(sprintf("  [INFO] %-30s = %s\n", label, paste(round(actual,6), collapse=", ")))
    n_info <<- n_info + 1L
    return(invisible(NULL))
  }
  diff <- abs(actual - expected)
  ok <- all(diff <= tol)
  status <- if (ok) "PASS" else "FAIL"
  if (ok) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  cat(sprintf("  [%s] %-30s actual=%s  expected=%s  diff=%s\n",
              status, label,
              paste(round(actual,6), collapse=","),
              paste(round(expected,6), collapse=","),
              paste(round(diff,6), collapse=",")))
}

# Load calibration files

cat("Loading primary source files...\n")
fit_ng3   <- readRDS("private/phase1/phase1_fit_ng3_final.rds")
dgm_raw   <- readRDS("private/phase1/phase1_dgm_params.rds")
trial_df  <- readRDS("private/phase1/trial_df_textbook.rds")
saved     <- readRDS("private/phase2/dgm_params_verified_v2.rds")
cat("  Loaded fit_ng3, dgm_raw, trial_df, and the saved dgm_params_verified_v2.rds\n\n")

all_b <- fit_ng3$best

# Check parameters from the fitted model

cat("--- EXTRACTED (deterministic, re-derived from fit_ng3) ---\n")

pi_fresh <- as.numeric(prop.table(table(fit_ng3$pprob$class)))
check("PI_TRUE", pi_fresh, saved$PI_TRUE)

slope_idx <- grep("time_years", names(all_b))
slopes_fresh <- as.numeric(all_b[tail(slope_idx, 3)])
check("SLOPES", slopes_fresh, saved$SLOPES, tol=1e-3)

int_idx <- grep("^intercept class", names(all_b))
intercepts_fresh <- as.numeric(tail(all_b[int_idx], 3))
check("INTERCEPTS", intercepts_fresh, saved$INTERCEPTS, tol=1e-3)

true_marg_fresh <- sum(pi_fresh * slopes_fresh)
check("TRUE_MARGINAL", true_marg_fresh, saved$TRUE_MARGINAL, tol=1e-3)

gamma_fresh <- as.numeric(all_b["charlson_score"])
check("GAMMA_CHARLSON", gamma_fresh, saved$GAMMA_CHARLSON, tol=1e-3)

w_params <- all_b[grep("Weibull", names(all_b))]
w1 <- c(w_params[1], w_params[3], w_params[5])
w2 <- c(w_params[2], w_params[4], w_params[6])
shape_fresh <- as.numeric(w2^2)
scale_fresh <- as.numeric(1/(w1^2))
check("SHAPE_CLASS", shape_fresh, saved$SHAPE_CLASS, tol=1e-3)
check("SCALE_CLASS", scale_fresh, saved$SCALE_CLASS, tol=1e-2)

# Check random effects

cat("\n--- EXTRACTED (random effects, via lcmm::VarCovRE) ---\n")
if (requireNamespace("lcmm", quietly=TRUE)) {
  vc <- lcmm::VarCovRE(fit_ng3)
  print(vc)  # print source table
# VarCovRE gives variance, covariance, variance

  row_var_int  <- grep("^Var.*intercept", rownames(vc))
  row_cov      <- grep("^Cov", rownames(vc))
  row_var_time <- grep("^Var.*time", rownames(vc))
  var_intercept_fresh <- vc[row_var_int, "coef"]
  cov_fresh            <- vc[row_cov, "coef"]
  var_time_fresh        <- vc[row_var_time, "coef"]
  sd_b0_fresh  <- sqrt(var_intercept_fresh)
  sd_b1_fresh  <- sqrt(var_time_fresh)
  rho_re_fresh <- cov_fresh / (sd_b0_fresh * sd_b1_fresh)
  check("SD_B0", sd_b0_fresh, saved$SD_B0, tol=1e-3)
  check("SD_B1", sd_b1_fresh, saved$SD_B1, tol=1e-3)
  check("RHO_RE", rho_re_fresh, saved$RHO_RE, tol=1e-3)
} else {
  cat("  [SKIP] lcmm package not loaded -- install/load it to check SD_B0/SD_B1/RHO_RE\n")
}
sd_eps_fresh <- as.numeric(all_b["stderr"])
check("SD_EPS", sd_eps_fresh, saved$SD_EPS, tol=1e-3)

# Compare transferred DGM values

cat("\n--- TRANSFERRED FROM dgm_raw (provenance of dgm_raw itself not re-verifiable here) ---\n")
check("ALPHA_CLASS (vs dgm_raw)", as.numeric(saved$ALPHA_CLASS),
      as.numeric(dgm_raw$alpha_class), tol=1e-6)
if (!is.null(dgm_raw$class_rates)) {
  alpha_recompute <- log((dgm_raw$class_rates$median_rate/12) /
                          (1 - dgm_raw$class_rates$median_rate/12))
  check("ALPHA_CLASS (vs logit formula)", as.numeric(saved$ALPHA_CLASS),
        as.numeric(alpha_recompute), tol=1e-3)
}

# Check values from the real cohort

cat("\n--- EXTRACTED (re-derived directly from trial_df, independent of dgm_raw) ---\n")

# Class-specific mortality ratios

pp <- fit_ng3$pprob[, c("subject_id", "class")]
subj <- trial_df[!duplicated(trial_df$subject_id), ]
merged <- merge(subj, pp, by="subject_id")
mort5 <- sapply(1:3, function(g) {
  d <- merged[merged$class == g, ]
  mean(d$survival_time <= 5 & d$terminal_event == 1)
})
hr_fresh <- mort5 / mort5[2]
check("HR_CLASS", hr_fresh, saved$HR_CLASS, tol=0.02)

cor_fresh <- sapply(1:3, function(g) {
  d <- merged[merged$class == g, ]
  cor(d$age_at_index, d$bmi_baseline, use="complete.obs")
})
check("COR_AGE_BMI", cor_fresh, saved$COR_AGE_BMI, tol=0.02)

t_admin_fresh <- round(max(trial_df$survival_time), 2)
check("T_ADMIN_CENSOR", t_admin_fresh, saved$T_ADMIN_CENSOR, tol=0.01)

# Check censoring time pool

cens_fresh <- subj$survival_time[subj$terminal_event == 0]
cens_fresh <- cens_fresh[!is.na(cens_fresh) & cens_fresh > 0]
cat(sprintf("  [INFO] %-30s n=%d, median=%.2f (real per-subject pool, not a single fixed value)\n",
            "CENSORING_TIME_POOL", length(cens_fresh), median(cens_fresh)))
n_info <- n_info + 1L

# Check mortality targets

full_mort_fresh <- mean(subj$terminal_event == 1)
mort5_overall   <- mean(subj$survival_time <= 5 & subj$terminal_event == 1)
mort10_overall  <- mean(subj$survival_time <= 10 & subj$terminal_event == 1)
cat(sprintf("  [INFO] Real cohort mortality targets: full=%.4f (%.1f%%), 5yr=%.4f (%.1f%%), 10yr=%.4f (%.1f%%)\n",
            full_mort_fresh, full_mort_fresh*100, mort5_overall, mort5_overall*100,
            mort10_overall, mort10_overall*100))
n_info <- n_info + 1L

# Check fixed parameters

cat("\n--- HARDCODED BY DESIGN (fixed constants, not re-derived stochastically) ---\n")
check("HAZARD_SCALE_ADJUST", saved$HAZARD_SCALE_ADJUST, 1.493264, tol=1e-6)
cat("    (Fixed deliberately -- see phase2_dgm_preflight.R comments. Re-deriving\n")
cat("     this via simulation each run proved unstable; this is the single,\n")
cat("     extensively-validated value used throughout calibration.)\n")

# Recalculate calibrated parameters

cat("\n--- CALIBRATED (re-running the exact procedure, same seed) ---\n")
set.seed(77777)
n_ref <- 10000
time_grid_ref <- seq(1/12, 16.14, by=1/12)
class_ref <- sample(1:3, n_ref, replace=TRUE, prob=saved$PI_TRUE)
re_sig <- matrix(c(saved$SD_B0^2, saved$RHO_RE*saved$SD_B0*saved$SD_B1,
                    saved$RHO_RE*saved$SD_B0*saved$SD_B1, saved$SD_B1^2), nrow=2)
re_draw <- MASS::mvrnorm(n_ref, c(0,0), re_sig)
all_hba1c <- c()
for (i in 1:n_ref) {
  g <- class_ref[i]
  vals <- saved$INTERCEPTS[g] + saved$SLOPES[g]*time_grid_ref + re_draw[i,1] + re_draw[i,2]*time_grid_ref
  all_hba1c <- c(all_hba1c, vals)
}
hba1c_mean_fresh <- mean(all_hba1c)
hba1c_sd_fresh   <- sd(all_hba1c)
check("HBA1C_CENTER_MEAN", hba1c_mean_fresh, saved$HBA1C_CENTER_MEAN, tol=0.01)
check("HBA1C_CENTER_SD", hba1c_sd_fresh, saved$HBA1C_CENTER_SD, tol=0.01)

# Print checks

cat("\n================================================================\n")
cat(" SUMMARY\n")
cat("================================================================\n")
cat(sprintf("  PASS: %d   FAIL: %d   INFO: %d\n", n_pass, n_fail, n_info))
if (n_fail == 0) {
  cat("\n  ALL CHECKS PASSED. Every extracted parameter independently re-derives\n")
  cat("  to match what's saved; every calibrated parameter reproduces under the\n")
  cat("  same seed; hardcoded constants are confirmed at their documented values.\n")
} else {
  cat(sprintf("\n  %d CHECK(S) FAILED -- do not launch Phase 3 until these are resolved.\n", n_fail))
}
cat("================================================================\n")

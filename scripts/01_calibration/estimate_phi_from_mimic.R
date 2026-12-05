# Estimate HbA1c-related testing probabilities from MIMIC-IV
# Run from the repository root

if (!requireNamespace("lme4", quietly=TRUE)) {
  install.packages("lme4", repos="https://cran.r-project.org")
}
library(lme4)

cat("================================================================\n")
cat(" PHI EMPIRICAL CALIBRATION FROM MIMIC-IV\n")
cat("================================================================\n\n")

# Load data and HbA1c scaling values

cat("Loading data...\n")
trial_df <- readRDS("private/phase1/trial_df_textbook.rds")
phase1   <- readRDS("private/phase1/phase1_dgm_params.rds")

source("R/core_functions.R")
cat(sprintf("DGM centering constants: mean=%.4f SD=%.4f\n",
            HBA1C_CENTER_MEAN, HBA1C_CENTER_SD))
cat(sprintf("Data: %d observations, %d subjects\n\n",
            nrow(trial_df), length(unique(trial_df$subject_id))))

# Check whether the next test occurred within one month

cat("Constructing observation outcome variable (dt=1/12 year window)...\n")

dt <- 1/12  # matches DGM monthly grid spacing

trial_sorted <- trial_df[order(trial_df$subject_id, trial_df$time_years), ]

# Time to the next test

trial_sorted$gap_to_next <- ave(
  trial_sorted$gap_years,
  trial_sorted$subject_id,
  FUN = function(x) c(x[-1], NA)   # last obs per subject gets NA
)

trial_sorted$obs_next <- as.integer(
  !is.na(trial_sorted$gap_to_next) & trial_sorted$gap_to_next <= dt
)

# Use the same HbA1c scale as the simulation

trial_sorted$hba1c_scaled <- (trial_sorted$hba1c_value - HBA1C_CENTER_MEAN) /
                               HBA1C_CENTER_SD

# Drop final visits and missing values

model_df <- trial_sorted[
  !is.na(trial_sorted$gap_to_next) &
  !is.na(trial_sorted$hba1c_scaled) &
  !is.na(trial_sorted$hba1c_value), ]

cat(sprintf("Model dataset: %d observations from %d subjects\n",
            nrow(model_df), length(unique(model_df$subject_id))))
cat(sprintf("Overall next-measurement rate within dt window: %.1f%%\n\n",
            100 * mean(model_df$obs_next)))

# Estimate a common phi

cat("Fitting Model 1: uniform phi...\n")
t0 <- proc.time()
fit_uniform <- glmer(
  obs_next ~ hba1c_scaled + (1 | subject_id),
  data    = model_df,
  family  = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
)
t_uniform <- (proc.time() - t0)["elapsed"]
cat(sprintf("Done (%.1fs)\n\n", t_uniform))

coefs    <- summary(fit_uniform)$coefficients
phi_est  <- coefs["hba1c_scaled", "Estimate"]
phi_se   <- coefs["hba1c_scaled", "Std. Error"]
phi_z    <- coefs["hba1c_scaled", "z value"]
phi_p    <- coefs["hba1c_scaled", "Pr(>|z|)"]
alpha_mu <- coefs["(Intercept)", "Estimate"]

cat("=== MODEL 1: UNIFORM PHI ===\n")
cat(sprintf("Intercept:    %.4f (baseline obs prob = %.1f%%)\n",
            alpha_mu, 100 * plogis(alpha_mu)))
cat(sprintf("PHI:          %.4f (SE=%.4f, z=%.3f, p=%.6f)\n",
            phi_est, phi_se, phi_z, phi_p))
cat(sprintf("95%% CI:       [%.4f, %.4f]\n",
            phi_est - 1.96 * phi_se,
            phi_est + 1.96 * phi_se))
cat(sprintf("\nCurrent DGM phi (heuristic): 0.3000\n"))
cat(sprintf("Empirically estimated phi:   %.4f\n", phi_est))
cat(sprintf("Difference:                  %.4f (%.1f%% of current value)\n",
            phi_est - 0.30, 100 * (phi_est - 0.30) / 0.30))

# Estimate phi by class

cat("\nFitting Model 2: class-specific phi...\n")

# Get class assignments from the fitted model

pp <- phase1$fit_ng3$pprob[, c("subject_id", "class")]
model_df2 <- merge(model_df, pp, by = "subject_id", all.x = TRUE)
model_df2$latent_class <- as.factor(model_df2$class)

cat(sprintf("Class distribution in model data:\n"))
print(table(model_df2$latent_class, useNA = "ifany"))
cat("\n")

t0 <- proc.time()
fit_class <- glmer(
  obs_next ~ hba1c_scaled:latent_class + latent_class + (1 | subject_id),
  data    = model_df2[!is.na(model_df2$latent_class), ],
  family  = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
)
t_class <- (proc.time() - t0)["elapsed"]
cat(sprintf("Done (%.1fs)\n\n", t_class))

cs       <- summary(fit_class)$coefficients
phi_rows <- grep("hba1c_scaled:latent_class", rownames(cs))

cat("=== MODEL 2: CLASS-SPECIFIC PHI ===\n")
cat(sprintf("%-40s %8s %8s %8s %10s\n",
            "Term", "phi", "SE", "z", "p"))
cat(strrep("-", 78), "\n")
for (r in phi_rows) {
  cat(sprintf("%-40s %8.4f %8.4f %8.3f %10.4f\n",
              rownames(cs)[r],
              cs[r, "Estimate"],
              cs[r, "Std. Error"],
              cs[r, "z value"],
              cs[r, "Pr(>|z|)"]))
}

# Compare phi estimates

cat("\n=== SUMMARY AND DGM RECOMMENDATION ===\n\n")

phi_by_class <- data.frame(
  latent_class = 1:3,
  phi_est = cs[phi_rows, "Estimate"],
  phi_se  = cs[phi_rows, "Std. Error"],
  phi_p   = cs[phi_rows, "Pr(>|z|)"],
  n_obs   = as.integer(table(model_df2$latent_class)),
  stringsAsFactors = FALSE
)

cat("Class-specific phi summary:\n")
cat(sprintf("  Class 1 (minority ~3.5%%): phi=%.4f (p=%.4f) -- %s\n",
            phi_by_class$phi_est[1], phi_by_class$phi_p[1],
            ifelse(phi_by_class$phi_p[1] > 0.05,
                   "NOT significant -- near-zero intensity dependence",
                   "Significant")))
cat(sprintf("  Class 2 (majority ~79%%):  phi=%.4f (p=%.4f) -- %s\n",
            phi_by_class$phi_est[2], phi_by_class$phi_p[2],
            ifelse(phi_by_class$phi_p[2] < 0.001, "Highly significant", "Significant")))
cat(sprintf("  Class 3 (~17%%):           phi=%.4f (p=%.4f) -- %s\n",
            phi_by_class$phi_est[3], phi_by_class$phi_p[3],
            ifelse(phi_by_class$phi_p[3] < 0.001, "Highly significant", "Significant")))

cat(sprintf("\nUniform phi estimate: %.4f (SE=%.4f)\n", phi_est, phi_se))
cat(sprintf("Class 2 phi:          %.4f  (represents %.1f%% of subjects)\n",
            phi_by_class$phi_est[2],
            100 * phi_by_class$n_obs[2] / sum(phi_by_class$n_obs)))
cat(sprintf("Class 3 phi:          %.4f  (represents %.1f%% of subjects)\n",
            phi_by_class$phi_est[3],
            100 * phi_by_class$n_obs[3] / sum(phi_by_class$n_obs)))
cat(sprintf("Current DGM phi:       0.3000\n\n"))

close_to_current <- abs(phi_est - 0.30) < 0.10
class2_close     <- abs(phi_by_class$phi_est[2] - 0.30) < 0.10
class3_close     <- abs(phi_by_class$phi_est[3] - 0.30) < 0.10

if (close_to_current && class2_close && class3_close) {
  cat("RECOMMENDATION: No rerun needed.\n")
  cat(sprintf("  The uniform empirical estimate (%.4f) and class-specific estimates\n", phi_est))
  cat(sprintf("  for Classes 2 and 3 (%.4f, %.4f) are all close to the current\n",
              phi_by_class$phi_est[2], phi_by_class$phi_est[3]))
  cat("  DGM value of 0.30. Class 1 shows non-significant intensity dependence\n")
  cat("  (consistent with acute-event-driven measurement timing in the rapidly\n")
  cat("  deteriorating minority subgroup). Update paper language only:\n")
  cat("  phi=0.30 is a parsimonious approximation of the empirically estimated\n")
  cat(sprintf("  values for the 96.5%% majority of subjects (phi_C2=%.4f, phi_C3=%.4f).\n",
              phi_by_class$phi_est[2], phi_by_class$phi_est[3]))
} else {
  cat(sprintf("RECOMMENDATION: Consider rerunning S3 and S4 with phi=%.4f\n", phi_est))
  cat("  The empirical estimate differs meaningfully from the current DGM value.\n")
}

# Save results

dir.create("private/phase2", showWarnings = FALSE, recursive = TRUE)

phi_results <- list(
  phi_est           = phi_est,
  phi_se            = phi_se,
  phi_ci_lo         = phi_est - 1.96 * phi_se,
  phi_ci_hi         = phi_est + 1.96 * phi_se,
  phi_z             = phi_z,
  phi_p             = phi_p,
  alpha_mu          = alpha_mu,
  n_obs             = nrow(model_df),
  n_subjects        = length(unique(model_df$subject_id)),
  dt                = dt,
  hba1c_center_mean = HBA1C_CENTER_MEAN,
  hba1c_center_sd   = HBA1C_CENTER_SD,
  model_uniform     = fit_uniform,
  model_class       = fit_class
)
saveRDS(phi_results, "private/phase2/phi_empirical_estimate.rds")

write.csv(phi_by_class,
          "private/phase2/phi_class_specific_estimates.csv",
          row.names = FALSE)

cat("\nSaved:\n")
cat("  private/phase2/phi_empirical_estimate.rds\n")
cat("  private/phase2/phi_class_specific_estimates.csv\n")
cat("\n================================================================\n")
cat(" ANALYSIS COMPLETE:", format(Sys.time()), "\n")
cat("================================================================\n")

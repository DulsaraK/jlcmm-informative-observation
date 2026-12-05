# Simulation and JLCMM fitting functions
# Restricted calibration objects must exist under private/ to source this file.
# The public ADEMP reproduction uses R/reference_values.R instead.

library(MASS)
library(lcmm)
library(survival)
library(lme4)
library(mclust)
if (!requireNamespace("combinat", quietly=TRUE))
  stop("Package 'combinat' is required. Install it before running this script.")
library(combinat)

# Load simulation parameters

.dgm <- readRDS("private/phase2/dgm_params_verified_v2.rds")

# Use empirical censoring times

.trial_df_raw <- readRDS("private/phase1/trial_df_textbook.rds")
.subj_raw <- .trial_df_raw[!duplicated(.trial_df_raw$subject_id), ]
CENSORING_TIME_POOL <- .subj_raw$survival_time[.subj_raw$terminal_event == 0]
CENSORING_TIME_POOL <- CENSORING_TIME_POOL[!is.na(CENSORING_TIME_POOL) & CENSORING_TIME_POOL > 0]
rm(.trial_df_raw, .subj_raw)

PI_TRUE        <- .dgm$PI_TRUE
INTERCEPTS     <- as.numeric(.dgm$INTERCEPTS)
SLOPES         <- as.numeric(.dgm$SLOPES)
TRUE_MARGINAL  <- .dgm$TRUE_MARGINAL
SD_B0          <- .dgm$SD_B0
SD_B1          <- .dgm$SD_B1
RHO_RE         <- .dgm$RHO_RE
SD_EPS         <- .dgm$SD_EPS
LAMBDA_BASE    <- .dgm$LAMBDA_BASE  # legacy parameter
HR_CLASS       <- .dgm$HR_CLASS
RHO_W          <- .dgm$RHO_W        # legacy parameter
# Class-specific Weibull parameters

SHAPE_CLASS    <- as.numeric(.dgm$SHAPE_CLASS)
SCALE_CLASS    <- as.numeric(.dgm$SCALE_CLASS)
stopifnot(length(SHAPE_CLASS) == 3, length(SCALE_CLASS) == 3)
HBA1C_CENTER_MEAN <- as.numeric(.dgm$HBA1C_CENTER_MEAN)
HBA1C_CENTER_SD   <- as.numeric(.dgm$HBA1C_CENTER_SD)
HAZARD_SCALE_ADJUST <- .dgm$HAZARD_SCALE_ADJUST  # single shared calibration multiplier
T_ADMIN_CENSOR <- .dgm$T_ADMIN_CENSOR
GAMMA_CHARLSON <- as.numeric(.dgm$GAMMA_CHARLSON)
ALPHA_CLASS    <- as.numeric(.dgm$ALPHA_CLASS)
COV_BY_CLASS   <- .dgm$COV_BY_CLASS
COR_AGE_BMI    <- .dgm$COR_AGE_BMI

classmb_formula <- ~ age_at_index + gender_male + bmi_baseline

cat("Core functions loaded. DGM parameters:\n")
cat("  TRUE_MARGINAL:", round(TRUE_MARGINAL, 5), "\n")
cat("  PI_TRUE:", round(PI_TRUE, 4), "\n")
cat("  LAMBDA_BASE:", LAMBDA_BASE, "| RHO_W:", RHO_W, "\n\n")

# Generate patient data, survival times and HbA1c tests

generate_dataset_fast <- function(n, phi,
                                   informative_dropout = TRUE,
                                   t_max = T_ADMIN_CENSOR,
                                   dt    = 1/12,
                                   seed  = NULL) {
  if (!is.null(seed)) set.seed(seed)

  INT <- as.numeric(INTERCEPTS); SLP <- as.numeric(SLOPES)
  ALP <- as.numeric(ALPHA_CLASS); HR  <- as.numeric(HR_CLASS)
  LAM_B <- as.numeric(LAMBDA_BASE); GAM_C <- as.numeric(GAMMA_CHARLSON)

  class_vec    <- sample(1:3, n, replace=TRUE, prob=PI_TRUE)
  age_vec      <- numeric(n); bmi_vec <- numeric(n)
  gender_vec   <- integer(n); charlson_vec <- integer(n)

  for (g in 1:3) {
    idx <- which(class_vec == g); ng_i <- length(idx)
    if (ng_i == 0) next
    cov_g <- COV_BY_CLASS[COV_BY_CLASS$class == g, ]
    gender_vec[idx]   <- rbinom(ng_i, 1, cov_g$gender_p)
    charlson_vec[idx] <- rpois(ng_i, cov_g$charlson_mean)
    if (g == 1 || abs(COR_AGE_BMI[g]) < 0.30) {
      age_vec[idx] <- pmax(18, pmin(100, rnorm(ng_i, cov_g$age_mean, cov_g$age_sd)))
      bmi_vec[idx] <- pmax(15, pmin(70,  rnorm(ng_i, cov_g$bmi_mean, cov_g$bmi_sd)))
    } else {
      sig <- matrix(c(cov_g$age_sd^2, COR_AGE_BMI[g]*cov_g$age_sd*cov_g$bmi_sd,
                      COR_AGE_BMI[g]*cov_g$age_sd*cov_g$bmi_sd, cov_g$bmi_sd^2), nrow=2)
      d <- MASS::mvrnorm(ng_i, c(cov_g$age_mean, cov_g$bmi_mean), sig)
      if (ng_i == 1) { age_vec[idx] <- pmax(18,pmin(100,d[1])); bmi_vec[idx] <- pmax(15,pmin(70,d[2])) }
      else { age_vec[idx] <- pmax(18,pmin(100,d[,1])); bmi_vec[idx] <- pmax(15,pmin(70,d[,2])) }
    }
  }

  re_sig <- matrix(c(SD_B0^2, RHO_RE*SD_B0*SD_B1, RHO_RE*SD_B0*SD_B1, SD_B1^2), nrow=2)
  re     <- MASS::mvrnorm(n, c(0,0), re_sig)
  b0_vec <- re[,1]; b1_vec <- re[,2]

  u_vec <- runif(n)
  surv_vec <- sapply(1:n, function(i) {
    g     <- class_vec[i]
    shape <- SHAPE_CLASS[g]
    scale <- SCALE_CLASS[g]
    hr    <- if (informative_dropout) HR[g] else 1  # extra hazard factor
    scale * (-log(u_vec[i]) / (HAZARD_SCALE_ADJUST * hr * exp(GAM_C*charlson_vec[i])))^(1/shape)
  })

  admin_censor_vec <- sample(CENSORING_TIME_POOL, n, replace=TRUE)
  followup_vec <- pmin(surv_vec, admin_censor_vec)
  terminal_vec <- as.integer(surv_vec <= admin_censor_vec)
  time_grid    <- seq(dt, t_max, by=dt)
  max_rows     <- n * (ceiling(t_max/dt) + 5L)

  out_id<-integer(max_rows); out_time<-numeric(max_rows); out_hba1c<-numeric(max_rows)
  out_class<-integer(max_rows); out_surv<-numeric(max_rows); out_event<-integer(max_rows)
  out_age<-numeric(max_rows); out_gend<-integer(max_rows); out_bmi<-numeric(max_rows)
  out_charl<-integer(max_rows)
  row_idx <- 1L

  for (i in 1:n) {
    g <- class_vec[i]
    alive_grid <- time_grid[time_grid <= followup_vec[i]]
    if (length(alive_grid) == 0L) {
      t_obs <- 0; h_obs <- INT[g] + b0_vec[i] + rnorm(1L,0,SD_EPS)
    } else {
      hba1c_true   <- INT[g] + SLP[g]*alive_grid + b0_vec[i] + b1_vec[i]*alive_grid
      hba1c_scaled <- (hba1c_true - HBA1C_CENTER_MEAN) / HBA1C_CENTER_SD
      p_obs        <- plogis(ALP[g] + phi*hba1c_scaled)
      observed     <- rbinom(length(alive_grid), 1L, p_obs)
      t_obs <- c(0, alive_grid[observed==1L])
      h_obs <- c(INT[g]+b0_vec[i]+rnorm(1L,0,SD_EPS),
                 hba1c_true[observed==1L]+rnorm(sum(observed),0,SD_EPS))
    }
    k <- length(t_obs); idx <- row_idx:(row_idx+k-1L)
    out_id[idx]<-i; out_time[idx]<-t_obs; out_hba1c[idx]<-h_obs; out_class[idx]<-g
    out_surv[idx]<-followup_vec[i]; out_event[idx]<-terminal_vec[i]
    out_age[idx]<-age_vec[i]; out_gend[idx]<-gender_vec[i]
    out_bmi[idx]<-bmi_vec[i]; out_charl[idx]<-charlson_vec[i]
    row_idx <- row_idx + k
  }

  valid <- 1:(row_idx-1L)
  data.frame(subject_id=out_id[valid], time_years=out_time[valid],
             hba1c_value=out_hba1c[valid], true_class=out_class[valid],
             survival_time=out_surv[valid], terminal_event=out_event[valid],
             age_at_index=out_age[valid], gender_male=out_gend[valid],
             bmi_baseline=out_bmi[valid], charlson_equiv=out_charl[valid],
             stringsAsFactors=FALSE)
}

# Fit linear mixed model for comparison

fit_naive_lme <- function(sim_df) {
  res <- tryCatch({
    m <- lme4::lmer(hba1c_value ~ time_years + (time_years | subject_id),
                     data=sim_df, control=lme4::lmerControl(
                       check.conv.singular="ignore", calc.derivs=FALSE))
    list(conv=1L, slope=as.numeric(lme4::fixef(m)["time_years"]))
  }, error=function(e) list(conv=0L, slope=NA_real_))
  res
}

# Match fitted class labels to the generating classes

resolve_label_switching <- function(fit) {
  pp_b   <- fit$pprob
  pi_est <- as.numeric(prop.table(table(factor(pp_b$class, levels=1:3))))
  sl_est <- as.numeric(fit$best[grep("time_years", names(fit$best))])

  perms  <- combinat::permn(3L)
  dists  <- sapply(perms, function(p)
    sum((sl_est[p]-SLOPES)^2) + sum((pi_est[p]-PI_TRUE)^2))
  best_p <- perms[[which.min(dists)]]

  list(
    slopes_ordered = sl_est[best_p],
    pi_ordered     = pi_est[best_p],
    perm           = best_p,
    switched       = !identical(best_p, 1:3),
    pp_relabelled  = local({
      pp2 <- pp_b
      remap <- integer(3); remap[best_p] <- 1:3
      pp2$class <- remap[pp_b$class]
      pp2
    })
  )
}

# Fit three-class JLCMM with multiple starting values

fit_jlcmm_target <- function(sim_df, scout_maxiter=15L, final_maxiter=150L,
                              gridsearch_rep=5L,
                              degenerate_ratio_bound=2.0) {

  bridge <- tryCatch(suppressWarnings(
    Jointlcmm(fixed=hba1c_value~time_years, random=~time_years,
              subject="subject_id", ng=1L,
              survival=Surv(survival_time,terminal_event)~charlson_equiv,
              hazard="Weibull", data=sim_df, verbose=FALSE)
  ), error=function(e) NULL)

  if (is.null(bridge) || bridge$conv != 1L)
    return(list(conv=0L, fit=NULL, bridge_conv = if(!is.null(bridge)) bridge$conv else NA_integer_,
                degenerate=NA))

  fit3 <- tryCatch(suppressWarnings(
    gridsearch(
      rep     = gridsearch_rep,
      maxiter = scout_maxiter,
      minit   = bridge,
      m = Jointlcmm(fixed=hba1c_value~time_years, mixture=~time_years,
                    random=~time_years, subject="subject_id",
                    classmb=classmb_formula, ng=3L,
                    survival=Surv(survival_time,terminal_event)~charlson_equiv,
                    hazard="Weibull", data=sim_df,
                    maxiter=final_maxiter, verbose=FALSE)
    )
  ), error=function(e) e)

  if (inherits(fit3, "error"))
    return(list(conv=0L, fit=NULL, bridge_conv=1L,
                error_msg=conditionMessage(fit3), degenerate=NA))

  if (is.null(fit3))
    return(list(conv=0L, fit=NULL, bridge_conv=1L, degenerate=NA))

  raw_conv <- fit3$conv
  conv_ok  <- as.integer(raw_conv == 1L)
  degenerate <- NA

  if (conv_ok == 1L) {
# Use matched labels for the rare-class check

    ls_check <- resolve_label_switching(fit3)
    pi1_est  <- ls_check$pi_ordered[1]
    pi1_true <- PI_TRUE[1]

# Flag rare classes outside the expected size range

    ratio <- pi1_est / pi1_true
    if (!is.na(ratio) && (ratio > degenerate_ratio_bound || ratio < (1/degenerate_ratio_bound))) {
      degenerate <- TRUE
    } else {
      degenerate <- FALSE
    }
  }

  list(conv=conv_ok, fit=fit3, bridge_conv=1L, raw_conv=raw_conv,
       degenerate=degenerate)
}

# Run one simulation replicate

compute_replicate <- function(scenario_label, phi, informative_dropout,
                               n, rep_id, seed) {

  t0 <- proc.time()
  sim_df <- generate_dataset_fast(n=n, phi=phi,
                                  informative_dropout=informative_dropout,
                                  seed=seed)
  unique_sim <- sim_df[!duplicated(sim_df$subject_id), ]

  out <- data.frame(
    scenario=scenario_label, phi=phi, informative_dropout=informative_dropout,
    n=n, rep_id=rep_id, seed=seed,
    n_subjects_actual=nrow(unique_sim),
    class1_n=sum(unique_sim$true_class==1),
    class2_n=sum(unique_sim$true_class==2),
    class3_n=sum(unique_sim$true_class==3),

    naive_conv=NA_integer_, naive_slope=NA_real_, naive_bias=NA_real_,

    bridge_conv=NA_integer_, jlcmm_conv=NA_integer_, jlcmm_raw_conv=NA_integer_,
    jlcmm_degenerate=NA,
    jlcmm_error_msg=NA_character_,
    jlcmm_marginal_slope=NA_real_, jlcmm_marginal_bias=NA_real_,
    jlcmm_class1_slope=NA_real_, jlcmm_class2_slope=NA_real_, jlcmm_class3_slope=NA_real_,
    jlcmm_class1_bias=NA_real_, jlcmm_class2_bias=NA_real_, jlcmm_class3_bias=NA_real_,
    label_switched=NA, ari=NA_real_, obs_class_cor=NA_real_,

    runtime_sec=NA_real_,
    stringsAsFactors=FALSE
  )

# Fit comparison model

  naive <- fit_naive_lme(sim_df)
  out$naive_conv  <- naive$conv
  out$naive_slope <- naive$slope
  if (naive$conv==1L) out$naive_bias <- naive$slope - TRUE_MARGINAL

# Remove classes with fewer than 5 patients

  if (any(c(out$class1_n, out$class2_n, out$class3_n) < 5)) {
    out$jlcmm_conv <- 0L
    out$runtime_sec <- (proc.time()-t0)["elapsed"]
    return(out)
  }

  jres <- fit_jlcmm_target(sim_df)
  out$bridge_conv <- jres$bridge_conv
  out$jlcmm_conv  <- jres$conv
  out$jlcmm_degenerate <- jres$degenerate

  if (!is.null(jres$error_msg)) out$jlcmm_error_msg <- jres$error_msg

# Keep the original model convergence code

  if (!is.null(jres$raw_conv)) out$jlcmm_raw_conv <- jres$raw_conv

# Keep flags separate from convergence status

  if (jres$conv == 1L && !is.null(jres$fit)) {

    ls <- resolve_label_switching(jres$fit)
    out$label_switched <- ls$switched

    marg_est <- sum(ls$pi_ordered * ls$slopes_ordered)
    out$jlcmm_marginal_slope <- marg_est
    out$jlcmm_marginal_bias  <- marg_est - TRUE_MARGINAL

    out$jlcmm_class1_slope <- ls$slopes_ordered[1]
    out$jlcmm_class2_slope <- ls$slopes_ordered[2]
    out$jlcmm_class3_slope <- ls$slopes_ordered[3]
    out$jlcmm_class1_bias  <- ls$slopes_ordered[1] - SLOPES[1]
    out$jlcmm_class2_bias  <- ls$slopes_ordered[2] - SLOPES[2]
    out$jlcmm_class3_bias  <- ls$slopes_ordered[3] - SLOPES[3]

# Calculate ARI

    pp_r <- ls$pp_relabelled
    est_cls <- pp_r$class[match(unique_sim$subject_id, pp_r$subject_id)]
    out$ari <- tryCatch(mclust::adjustedRandIndex(unique_sim$true_class, est_cls),
                        error=function(e) NA_real_)

    obs_n   <- tapply(sim_df$subject_id, sim_df$subject_id, length)
    surv_r  <- unique_sim$survival_time[match(names(obs_n), unique_sim$subject_id)]
# Exclude baseline testing when counting follow-up tests

    rate_r  <- (as.numeric(obs_n) - 1) / pmax(surv_r, 0.1)
    cls_for_id <- pp_r$class[match(names(obs_n), pp_r$subject_id)]
    out$obs_class_cor <- tryCatch(
      cor(rate_r, as.numeric(cls_for_id), method="spearman", use="complete.obs"),
      error=function(e) NA_real_)
  }

  out$runtime_sec <- (proc.time()-t0)["elapsed"]
  out
}

# Run simulation block and save each replicate

run_block <- function(scenario_label, phi, informative_dropout, n, B=120L,
                       base_seed=10000L, out_dir="reproduced/simulation") {

  block_id  <- sprintf("%s_n%d", scenario_label, n)
  block_dir <- file.path(out_dir, block_id)
  if (!dir.exists(block_dir)) dir.create(block_dir, recursive=TRUE)
  csv_path  <- file.path(block_dir, "results.csv")
  lock_path <- file.path(block_dir, ".lock")

# Prevent duplicate block runs

  if (file.exists(lock_path)) {
    lock_age_min <- as.numeric(difftime(Sys.time(),
                    file.info(lock_path)$mtime, units="mins"))
    if (lock_age_min < 30) {
      stop(sprintf(
        "BLOCK %s appears to already be running (lock file is %.1f min old).\n",
        block_id, lock_age_min),
        "If you are certain no other process is running this block (e.g. it\n",
        "crashed without cleaning up), delete the .lock file and re-run:\n",
        sprintf("  file.remove('%s')\n", lock_path))
    } else {
      cat(sprintf("  Stale lock (%.0f min old) — assuming previous run crashed, continuing.\n",
                  lock_age_min))
    }
  }
  file.create(lock_path)
  on.exit(suppressWarnings(file.remove(lock_path)), add=TRUE)

# Resume from saved replicates

  start_rep <- 1L
  if (file.exists(csv_path)) {
    existing <- tryCatch(read.csv(csv_path), error=function(e) NULL)
    if (!is.null(existing)) start_rep <- max(existing$rep_id, na.rm=TRUE) + 1L
  }

  cat(sprintf("\n=== BLOCK %s ===\n", block_id))
  cat(sprintf("  phi=%.2f dropout=%s n=%d B=%d | resuming from rep %d\n",
              phi, informative_dropout, n, B, start_rep))

  if (start_rep > B) {
    cat("  Already complete.\n")
    return(invisible(NULL))
  }

  for (rep_id in start_rep:B) {
    seed_r <- base_seed + rep_id
    res <- tryCatch(
      compute_replicate(scenario_label, phi, informative_dropout, n, rep_id, seed_r),
      error = function(e) {
        cat(sprintf("  Rep %d ERROR: %s\n", rep_id, e$message))
        NULL
      }
    )

    if (!is.null(res)) {
      write.table(res, csv_path, sep=",", row.names=FALSE,
                  col.names=!file.exists(csv_path), append=file.exists(csv_path))

      if (rep_id %% 10 == 0 || rep_id == B) {
        cat(sprintf("  [%s] rep %d/%d done | jlcmm_conv=%s bias=%s (%.1fs)\n",
                    format(Sys.time(), "%H:%M:%S"), rep_id, B,
                    res$jlcmm_conv,
                    if(!is.na(res$jlcmm_marginal_bias)) round(res$jlcmm_marginal_bias,5) else "NA",
                    res$runtime_sec))
      }
    }
  }

  cat(sprintf("=== BLOCK %s COMPLETE ===\n", block_id))
  invisible(NULL)
}

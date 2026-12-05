# Simulation Study Design and Reporting (ADEMP Framework)

The design, execution, and evaluation of the completed joint latent class mixed model (JLCMM) simulation study were documented according to the ADEMP framework (Morris, White, & Crowther, 2019).

## 1. Aims

- **Primary aim:** The robustness of JLCMM estimation to observation dependent on underlying HbA1c was evaluated using convergence, marginal trajectory-slope bias, and overall class agreement.
- **Secondary aims:** Latent-class recovery, particularly for the smallest generating class, was assessed using adjusted Rand index (ARI) and a class-proportion distortion diagnostic. Variation in rare-class sparsity and model-fitting feasibility was examined across sample sizes ($n=100$ to $1{,}000$).

## 2. Data-generating mechanisms

The joint latent class modelling framework described by Lin et al. (2002) and Proust-Lima et al. (2014) was used, with estimation implemented through the `lcmm` package (Proust-Lima et al., 2017). The simulation was calibrated using a three-class JLCMM selected by BIC from models fitted to MIMIC-IV v3.1, based on 5,448 patients with type 2 diabetes and 56,937 HbA1c measurements. The estimated class proportions were used as fixed generating probabilities.

**Table 1. Empirically calibrated latent-class proportions and HbA1c slopes.**

| Generating class | Probability | HbA1c slope (percentage points/year) |
| --- | ---: | ---: |
| 1 (rare class) | 0.034508 | −0.236360 |
| 2 | 0.794053 | +0.046989 |
| 3 | 0.171439 | +0.025732 |

The generating marginal slope was +0.033567 percentage points/year, calculated as the probability-weighted average of class-specific slopes. Class-specific intercepts, random-effect and residual variances, survival parameters, observation intercepts, and covariate distributions were obtained from the restricted calibration objects used by [`R/core_functions.R`](../R/core_functions.R). They are not distributed as patient-level or model-object RDS files.

Patient covariates were sampled from class-specific distributions for age, sex, BMI and a Charlson-score analogue. Age and BMI were jointly generated for classes with sufficiently strong age–BMI correlation in the calibration; the remaining covariates were generated using the code's class-specific Bernoulli, Poisson or normal distributions.

### Longitudinal HbA1c process

For patient *i* in generating class *g*, the underlying trajectory was linear:

$$
\mu_{ig}(t)=\beta_{0g}+\beta_{1g}t+b_{0i}+b_{1i}t,
$$

where the random intercept and random slope were drawn from a bivariate normal distribution with calibrated standard deviations and correlation. A recorded HbA1c measurement was generated as

$$
Y_{ig}(t)=\mu_{ig}(t)+\varepsilon_{it}, \qquad
\varepsilon_{it}\sim N(0,\sigma_\varepsilon^2).
$$
The probability of recording an HbA1c measurement depended on the underlying HbA1c trajectory, excluding random measurement error.

### Survival and censoring

Survival times were generated from class-specific Weibull distributions in every scenario, with a Charlson-score effect on the hazard. The implemented inverse-transform generation was

$$
T_i=s_g\left[\frac{-\log U_i}{a\,h_g\,\exp(\gamma C_i)}\right]^{1/k_g},
$$

where $U_i\sim\mathrm{Uniform}(0,1)$, $k_g$ and $s_g$ are class-specific Weibull shape and scale parameters, $C_i$ is the Charlson-score analogue, and $a$ is a common calibrated hazard multiplier. The additional class-specific multiplier $h_g$ equals 1 in S1/S3 and the calibrated `HR_CLASS[g]` in S2/S4. Thus, mortality was not introduced for the first time in S2/S4; instead, an additional class-specific hazard perturbation was introduced.

Independent censoring times were sampled from the empirical censoring-time pool derived from the restricted MIMIC-IV cohort. Follow-up ended at the earlier of the generated event and censoring time. The candidate measurement grid was monthly ($\Delta t=1/12$ year), up to the calibrated grid horizon; measurements after follow-up ended were not generated.

### Selective HbA1c observation

The observation mechanism was motivated by concerns about informative visit processes in routinely collected longitudinal health data (Gasparini et al., 2020). The following mechanism was implemented for the present simulation.

Baseline HbA1c was always recorded. At each eligible subsequent monthly time point, whether HbA1c was recorded was determined by a Bernoulli draw, with probability


$$
\Pr(R_{it}=1\mid g,\mu_{ig}(t))=
\mathrm{logit}^{-1}\left[
\alpha_g+\phi\frac{\mu_{ig}(t)-m_H}{s_H}
\right].
$$


where $\alpha_g$ is the class-specific observation intercept and $m_H,s_H$ are calibrated HbA1c centering constants. $\phi=0$ and $\phi=0.30$ were used in the main comparison. The value 0.30 was selected for the main simulation runs; an empirical-testing analysis is supplied in [`scripts/01_calibration/estimate_phi_from_mimic.R`](../scripts/01_calibration/estimate_phi_from_mimic.R), but the main parameter should not be described as the exact fitted estimate from that auxiliary analysis.

Importantly, even with $\phi=0$, observation probabilities may differ by latent class through $\alpha_g$. Therefore S1 and S2 are no additional outcome-dependence comparators, not universally noninformative-observation settings.

### Main Factorial Design
**Table 2. Simulation scenarios and factorial design.**

| Scenario (archived name) | Outcome dependence $\phi$ | Additional class-specific mortality-hazard perturbation |
| --- | ---: | --- |
| `S1_Baseline` | 0 | No |
| `S2_Dropout` | 0 | Yes |
| `S3_Intensity` | 0.30 | No |
| `S4_Both` | 0.30 | Yes |

- **Sample sizes:** $n\in\{100,200,500,1000\}$.
- **Replications:** 120 independent generated datasets per scenario–size combination; 4 × 4 × 120 = 1,920 archived main replications.
- **Primary contrasts:** S1 was compared with S3 and S2 with S4 to assess added outcome-dependent observation within each mortality setting. S1 was compared with S2 and S3 with S4 to assess additional mortality perturbation within each observation setting.
- **Replication-count rationale:** A total of 120 replications per combination were used, accommodating computationally intensive multi-start JLCMM fitting. MCSEs were reported to quantify simulation uncertainty; no numerical MCSE precision target was recorded.

### Archived sensitivity analyses

The included outputs contain two stronger outcome-dependence settings for S3 at $n=500$: $\phi=0.60$ and $\phi=1.00$, with 60 replications each, at [`results/replicates/sensitivity/`](../results/replicates/sensitivity/). The corresponding runner is [`scripts/03_run_sensitivity_phi.R`](../scripts/03_run_sensitivity_phi.R).

### Realised generating class sizes

The public replicate files record generating class counts. Across the four main scenarios, the mean realised size of the rare class ranged from 3.35 to 3.56 patients at $n=100$, and from 34.03 to 35.02 at $n=1{,}000$ (120 replications per scenario). At $n=100$, the five-patient class-size criterion used in the analysis was not met in 85–91 of 120 replicates per scenario. These are summaries of the *generated classes*, not estimated prevalence or class-recovery performance. The archived per-replicate CSVs do not contain observed HbA1c visit counts or event totals; realised visit rates and mortality proportions therefore cannot be reconstructed from those files alone.

### Random-number generation

[`scripts/02_run_simulation_worker.R`](../scripts/02_run_simulation_worker.R) assigns each scenario and sample size a distinct base seed:

```r
base_seed <- 1000000L + scenario_index * 100000L + size_index * 10000L
seed_for_replication <- base_seed + rep_id
```

Each replicate calls `set.seed(seed_for_replication)` before data generation. The scripts do not explicitly set `RNGkind()` or specify L'Ecuyer-CMRG. The exact historical RNG defaults therefore depend on the R environment used for execution.

## 3. Estimands and targets

1. **Marginal HbA1c slope:** $\theta=\sum_{g=1}^3\pi_g\beta_{1g}=0.0335666794$ HbA1c percentage points/year. In fitted JLCMMs, the corresponding estimate was calculated as the estimated class-proportion-weighted average of the aligned class slopes.
2. **Class-specific slopes:** Each fitted class slope was compared with the corresponding generating slope after permutation matching.
3. **Latent class membership:** Agreement between generating classes and maximum-posterior-probability fitted classes, summarised using ARI.
4. **Rare-class prevalence:** Proportion of subjects assigned to the fitted class matched to generating Class 1 (true generating proportion approximately 3.45%). The implementation uses maximum-posterior class assignments, not a direct estimate from the multinomial class-membership coefficients.

The simulation true values are also recorded in [`R/reference_values.R`](../R/reference_values.R).

## 4. Estimation methods and quality rules

### Fitted models

- **JLCMM:** `lcmm::Jointlcmm`, with `fixed = hba1c_value ~ time_years`, `mixture = ~ time_years`, `random = ~ time_years`, `ng = 3`, class membership model `~ age_at_index + gender_male + bmi_baseline`, and survival model `Surv(survival_time, terminal_event) ~ charlson_equiv` with Weibull baseline hazards.
- **Initialisation:** A converged one-class `Jointlcmm` bridge model was fitted. The three-class model was then fitted using `lcmm::gridsearch` with 5 random starts, 15 exploratory iterations per start, and 150 maximum iterations for the final fit as passed to `Jointlcmm`.
- **Naive comparator:** `lme4::lmer(hba1c_value ~ time_years + (time_years | subject_id))`, attempted on every generated replicate, including those subsequently excluded from JLCMM fitting. In the archived ADEMP table, its reported slope bias and `naive_conv_rate` were nevertheless summarised within the converged, unflagged JLCMM subset to permit a paired comparison. The `naive_conv` indicator records whether `lmer` returned without an error; it is not a separately checked optimiser-convergence diagnostic.
- **Numerical convergence:** A JLCMM was counted as converged when the fitted object reported `conv == 1`. No separately coded positive-definite-Hessian or boundary-variance exclusion criterion was applied.

### Label switching

Latent-class labels are exchangeable, motivating explicit label alignment (Stephens, 2000). The matching rule below was implemented specifically for this simulation.

For converged three-class fits, all six permutations of class labels were evaluated using `combinat::permn(3L)`. The selected permutation minimised the sum of squared differences between estimated and known generating class-specific slopes, plus the sum of squared differences between hard-assignment class proportions and generating class proportions. The permutation was applied to class-specific estimates and assigned class labels before computing their corresponding diagnostics. This matching is simulation-specific because the generating truth is known; ARI itself is invariant to class-label permutations.

### Pre-fitting and post-fitting rules

- **Pre-fitting:** If any generating class had fewer than five patients, JLCMM fitting was not attempted. Such a replicate was recorded as `jlcmm_conv = 0` and remained in the overall convergence denominator. The naive mixed model was attempted separately before this JLCMM-specific check.
- **Post-fitting rare-class flag:** Among fits with `conv == 1`, the class matched to the rare generating class was flagged (`jlcmm_degenerate = TRUE`) if its assigned-class proportion was outside 0.5–2 times the generating value (approximately 1.725%–6.902%). This is a pragmatic, truth-based proportion diagnostic, not a general real-data convergence test.
- **Valid-fit subset:** Reported JLCMM slope bias and ARI were calculated for converged, unflagged fits. The prevalence-distortion rate instead used all converged fits as its denominator, including flagged fits.

## 5. Performance measures and Monte Carlo uncertainty

The archived 33-column main-study ADEMP table is [`results/summary/ademp_performance_table.csv`](../results/summary/ademp_performance_table.csv), based on the main analysis workflow ([`scripts/04_analyze_results.R`](../scripts/04_analyze_results.R)); the original table is independently checked by [`scripts/reproduce_ademp_public.R`](../scripts/reproduce_ademp_public.R). Let $n_{\mathrm{sim}}$ denote the number of generated replicates (120 per main-study combination; 60 per archived sensitivity run), $B_{\mathrm{conv}}$ the number of converged JLCMM fits, and $B_{\mathrm{valid}}$ the number both converged and passing the rare-class diagnostic. Let \(B_{\mathrm{attempt}}\) denote the number of datasets in which JLCMM fitting was attempted (all generating classes contained at least five patients).The main ADEMP CSV summarises the 120-replication main study; the sensitivity runs are archived separately as replicate-level CSVs.

**Table 3. Definitions, calculations, and denominators of simulation performance measures.**

| Measure | Denominator | Calculation / interpretation |
| --- | --- | --- |
| JLCMM fitting-attempt rate | All $n_{\mathrm{sim}}$ generated datasets | $B_{\mathrm{attempt}}/n_{\mathrm{sim}}$; the pre-fitting exclusion rate is its complement. Derivable from replicate CSVs but not separately reported in the archived ADEMP table. |
| Overall JLCMM fit-success rate and MCSE | All $n_{\mathrm{sim}}$ datasets, including those not fitted | $\widehat p=B_{\mathrm{conv}}/n_{\mathrm{sim}}$; binomial MCSE $=\sqrt{\widehat p(1-\widehat p)/n_{\mathrm{sim}}}$. Reported as `conv_rate` in the archived table. |
| Convergence among attempted fits | All $B_{\mathrm{attempt}}$ datasets where JLCMM fitting was attempted | $B_{\mathrm{conv}}/B_{\mathrm{attempt}}$; separates numerical convergence from pre-fitting exclusions. Derivable from replicate CSVs but not separately reported in the archived ADEMP table. |
| Rare-class prevalence-distortion rate and MCSE | All $B_{\mathrm{conv}}$ converged JLCMM fits | Fraction flagged because the aligned rare-class proportion was outside 0.5–2 times the generating value; binomial MCSE calculated using $B_{\mathrm{conv}}$. |
| Valid-fit rate | All $n_{\mathrm{sim}}$ generated datasets | $B_{\mathrm{valid}}/n_{\mathrm{sim}}$; valid fits were converged and passed the rare-class diagnostic. |
| Marginal HbA1c slope bias, relative bias, EmpSE and MCSE | $B_{\mathrm{valid}}$ fits with recorded estimates | Bias = mean estimated-minus-generating slope; relative bias (%) = $100\times\mathrm{Bias}/\lvert\theta\rvert$; EmpSE = sample SD of estimated slopes; MCSE = $\mathrm{EmpSE}/\sqrt{B_{\mathrm{valid}}}$. |
| Class-specific slope bias, relative bias and MCSE | $B_{\mathrm{valid}}$ fits with recorded estimates | Bias = mean aligned estimated-minus-generating class-specific slope; relative bias (%) = $`100\times\mathrm{Bias}_g/\lvert\beta_{1g}\rvert`$; MCSE = $`\mathrm{SD}(\widehat{\beta}_{1g})/\sqrt{B_{\mathrm{valid}}}`$. |
| Conditional mean ARI and MCSE | $B_{\mathrm{valid}}$ fits | Mean adjusted Rand index between generating and hard-assigned classes; MCSE = $\mathrm{SD}(\mathrm{ARI})/\sqrt{B_{\mathrm{valid}}}$. |
| Naive `lmer` slope bias and reported fit-success rate | JLCMM valid-fit subset in the archived ADEMP table | Naive slope bias is the mean `lmer` slope minus the generating marginal slope. Although `lmer` was attempted on all generated datasets, the archived summary uses the JLCMM valid-fit subset. |


The archived table also reports realised counts (`B_total`, `n_converged`, `n_degenerate`, `n_valid`, `n_valid_fits`), mean observation–assigned-class rank correlation, and the proportion requiring label alignment; these are descriptive or diagnostic summaries. The original `naive_empSE` and `naive_MCSE` fields are missing (`NA`) for all 16 main combinations, not zero. The public reproduction script computes their values from the same JLCMM valid-fit subset in a separate file (`reproduced/naive_uncertainty_separate.csv`), without changing the archived table.

**Precision and interval performance:** Marginal-slope EmpSE and MCSE are reported, but RMSE and 95% confidence-interval coverage were not calculated in the archived ADEMP results. Coverage cannot be inferred from between-replicate variability alone; it would require per-fit interval estimates or suitable within-fit variance estimates, which were not archived as performance outputs. No RMSE or coverage result is claimed here.

ARI measures overall assignment agreement, not sensitivity/recall for the rare class specifically. Stable estimated rare-class prevalence does not guarantee correct rare-class assignments. Between-scenario comparisons of conditional ARI or slope bias must account for the different numbers of retained fits.

## 6. Reproducibility and software

From the repository root, the publicly reproducible ADEMP analysis can be checked using:

```r
source("scripts/reproduce_ademp_public.R")
```

This uses the 16 archived main result CSVs and verifies 1,920 replications and 33 ADEMP summary columns, writing separate outputs under `reproduced/`. The public verification has been successfully executed in RStudio on Windows.

The original full simulation additionally requires restricted empirical calibration parameters and censoring times (including `private/phase1/trial_df_textbook.rds` and `private/phase2/dgm_params_verified_v2.rds`); these inputs are not included in the public repository.

**Software:** The simulation and analysis were implemented in R using `lcmm` (`Jointlcmm`, `gridsearch`), `MASS`, `survival`, `lme4`, `mclust`, `combinat`, and `tidyverse`. During repository preparation (December 2026), the verified environment used R 4.6.0 and `lcmm` 2.2.2. The exact software versions used for the original simulation runs were not archived.

## 7. Selected findings

- **Convergence was not sufficient to ensure unbiased trajectory estimation:** At n = 1,000, similar convergence rates (94.2% in S3 vs. 92.5% in S1) and conditional mean ARI values (0.747 vs. 0.753) were observed. The ARI difference was small relative to Monte Carlo uncertainty (MCSEs: 0.016 and 0.014), while marginal HbA1c slope bias changed from −0.0009 to +0.0041 percentage points/year.

- **Better class recovery was observed at larger sample sizes:** Across scenarios, mean ARI values increased from **0.541–0.608 at n = 200** to 0.695–0.729 at n = 500 and 0.737–0.766 at n = 1,000, among converged, unflagged fits.

- **Lower rare-class prevalence distortion was observed at larger sample sizes:** Distortion rates decreased from 48.1%–62.7% at n = 200 to 19.4%–32.4% at n = 1,000, although rare-class prevalence estimation remained imperfect.


### Summary of simulation performance

**Table 4. JLCMM performance across simulation scenarios and sample sizes.** Values are presented as estimates with Monte Carlo standard errors (MCSEs) in parentheses.

| n | Scenario | Fit success % (MCSE) | Valid fits | Slope bias (MCSE) | Mean ARI (MCSE) | Rare-class distortion % (MCSE) |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| 200 | S1 | 62.5 (4.4) | 28 | -0.00196 (0.00305) | 0.565 (0.052) | 62.7 (5.6) |
| 200 | S2 | 55.8 (4.5) | 28 | -0.00007 (0.00411) | 0.541 (0.052) | 58.2 (6.0) |
| 200 | S3 | 64.2 (4.4) | 40 | -0.00192 (0.00324) | 0.608 (0.042) | 48.1 (5.7) |
| 200 | S4 | 65.0 (4.4) | 34 | +0.00229 (0.00367) | 0.573 (0.046) | 56.4 (5.6) |
| 500 | S1 | 89.2 (2.8) | 60 | +0.00228 (0.00139) | 0.712 (0.019) | 43.9 (4.8) |
| 500 | S2 | 80.8 (3.6) | 55 | +0.00067 (0.00140) | 0.729 (0.015) | 43.3 (5.0) |
| 500 | S3 | 88.3 (2.9) | 63 | +0.00209 (0.00150) | 0.695 (0.027) | 40.6 (4.8) |
| 500 | S4 | 77.5 (3.8) | 60 | +0.00067 (0.00153) | 0.711 (0.023) | 35.5 (5.0) |
| 1,000 | S1 | 92.5 (2.4) | 75 | -0.00091 (0.00086) | 0.753 (0.014) | 32.4 (4.4) |
| 1,000 | S2 | 82.5 (3.5) | 73 | +0.00090 (0.00082) | 0.766 (0.009) | 26.3 (4.4) |
| 1,000 | S3 | 94.2 (2.1) | 86 | +0.00410 (0.00071) | 0.747 (0.016) | 23.9 (4.0) |
| 1,000 | S4 | 85.8 (3.2) | 83 | +0.00384 (0.00101) | 0.737 (0.018) | 19.4 (3.9) |

*Note:* Each setting included 120 generated replicates. Fit success was calculated across all generated datasets, including pre-fitting exclusions. Slope bias (HbA1c percentage points/year) and mean ARI were evaluated among converged, unflagged fits; rare-class distortion was evaluated among all converged fits. MCSEs for percentage measures are expressed in percentage points.

Results for n = 100 were omitted from this summary because the minimum class-size criterion left only 1–8 valid fits per scenario. All results, including n = 100, are available in the [full ADEMP performance table](../results/summary/ademp_performance_table.csv).
All reported performance estimates and Monte Carlo standard errors were independently reproduced from the archived simulation outputs using [`scripts/reproduce_ademp_public.R`](../scripts/reproduce_ademp_public.R)
.

**Key finding:** Under the simulated observation mechanisms, convergence was frequently achieved, and better overall class recovery was observed with increasing sample size. However, convergence and favourable overall ARI did not guarantee unbiased trajectory estimation or accurate rare-class prevalence recovery. No clear difference in conditional mean ARI between S1 and S3 was established at n = 1,000.

Full results: [ADEMP performance table](../results/summary/ademp_performance_table.csv) and [convergence and class-recovery summary](../results/summary/verified_main_summary.csv).

## 8. Limitations

- At n = 100, 70.8%–75.8% of replicates were not fitted to avoid unstable estimation in very small classes. ARI and slope bias were assessed among converged, unflagged fits, while rare-class distortion was assessed among all converged fits.
- Calibration was based on 5,448 MIMIC-IV patients. Fifteen additional patients (0.27% of the cleaned cohort) were excluded because of a timestamp-processing issue; the original calibration was retained.
- The 120 replications per setting limited precision for some performance comparisons, particularly where few valid fits remained. MCSEs were reported to quantify this uncertainty.
## References

- Gasparini, A., Abrams, K. R., Barrett, J. K., Major, R. W., Sweeting, M. J., Brunskill, N. J., & Crowther, M. J. (2020). Mixed-effects models for health care longitudinal data with an informative visiting process: A Monte Carlo simulation study. *Statistica Neerlandica*, 74(1), 5–23. https://doi.org/10.1111/stan.12188
- Lin, H., Turnbull, B. W., McCulloch, C. E., & Slate, E. H. (2002). Latent class models for joint analysis of longitudinal biomarker and event process data: Application to longitudinal prostate-specific antigen readings and prostate cancer. *Journal of the American Statistical Association*, 97, 53–65. https://doi.org/10.1198/016214502753479220
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine*, 38(11), 2074–2102. https://doi.org/10.1002/sim.8086
- Proust-Lima, C., Séne, M., Taylor, J. M. G., & Jacqmin-Gadda, H. (2014). Joint latent class models for longitudinal and time-to-event data: A review. *Statistical Methods in Medical Research*, 23(1), 74–90. https://doi.org/10.1177/0962280212445839
- Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended mixed models using latent classes and latent processes: The R package lcmm. *Journal of Statistical Software*, 78(2), 1–56. https://doi.org/10.18637/jss.v078.i02
- Stephens, M. (2000). Dealing with label switching in mixture models. *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 62(4), 795–809. https://doi.org/10.1111/1467-9868.00265

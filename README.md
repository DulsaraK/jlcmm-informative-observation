# JLCMM robustness to outcome-dependent HbA1c observation

**Independent simulation study · R · MIMIC-IV-calibrated · 1,920 main replicates**

## Motivation

This study originated from a clinical research question: whether longitudinal HbA1c data from a local diabetes clinic could be used to identify patient subgroups for targeted care. In the local clinic, patients with poorer glycaemic control were monitored more frequently, while stable patients were sometimes tested only annually.

This motivated an investigation of two methodological questions before applying joint latent class mixed models (JLCMMs) to the clinic data: how outcome-dependent HbA1c testing influences longitudinal trajectory estimation, and how accurately small patient subgroups can be recovered under selective observation. A simulation study calibrated using MIMIC-IV data was conducted to evaluate these questions.

## Research objectives

Joint latent class mixed models (JLCMMs) link longitudinal HbA1c trajectories and survival through latent classes, but do not explicitly model when HbA1c is measured.

This study investigated two questions:

**Primary:** How robust is JLCMM estimation when the probability of observing HbA1c depends on its underlying value? 
This was evaluated by comparing overall JLCMM fit success, marginal HbA1c slope bias, and latent-class recovery across scenarios with and without additional outcome-dependent observation.

**Secondary:** How well are latent classes, particularly a rare class, recovered under selective observation and across sample sizes? This was assessed using adjusted Rand index (ARI) and rare-class proportion diagnostics across sample sizes.

Additional class-specific mortality perturbations were included to examine whether model performance changed under different survival settings.

Calibration used MIMIC-IV v3.1 data from 5,448 patients with type 2 diabetes (56,937 HbA1c measurements). No patient-level data are included.

## Simulation design

- **Generating classes:** Proportions of 3.45%, 79.41%, and 17.14% from a three-class JLCMM fitted to MIMIC-IV, treated as known in the simulation.
- **Sample sizes:** 100, 200, 500, 1,000; 120 replicates per scenario–size combination (16 combinations).
- **Selective observation:** At potential monthly visits, the recording probability was `plogis(alpha_class + phi * scaled_underlying_HbA1c)`; baseline HbA1c was always recorded.
- **Mortality mechanism:** All scenarios included class-specific Weibull survival. S2 and S4 added class-specific hazard multipliers to assess performance under stronger mortality differences between classes.
- **Evaluation:** Multi-start JLCMM fitting, class-label alignment, overall fit success, marginal and class-specific slope bias, adjusted Rand index (ARI), and rare-class prevalence distortion (estimated matched rare-class proportion outside 0.5–2 times its generating proportion).

| Scenario | Outcome dependence (φ) | Additional class-specific mortality perturbation |
| --- | ---: | --- |
| S1 | 0 | No |
| S2 | 0 | Yes |
| S3 | 0.30 | No |
| S4 | 0.30 | Yes |

The scenarios form a 2 × 2 design. Comparing S1 vs S3 and S2 vs S4 examines added outcome-dependent observation under two mortality settings. Comparing S1 vs S2 and S3 vs S4 examines sensitivity to the additional mortality perturbation.

All scenarios retain class-specific observation intercepts and Weibull survival, so φ = 0 does not imply fully noninformative observation.

**Detailed methodology:** [Simulation Study Design and Reporting (ADEMP Framework)](docs/simulation_study_report.md).

## Main simulation results

- **Marginal HbA1c trajectory estimation:** At n = 1,000, overall JLCMM fit-success rates were similar in S1 (92.5%) and S3 (94.2%). Conditional mean ARI values were also similar (0.753 and 0.747, respectively), with the difference being small relative to Monte Carlo uncertainty (MCSEs of 0.014 and 0.016). However, marginal HbA1c slope bias increased from −0.0009 in S1 to +0.0041 percentage points/year in S3, a difference of approximately 0.0050 percentage points/year under additional outcome-dependent observation.

![Mean marginal HbA1c slope bias across scenarios at n = 1,000](figures/marginal_slope_bias_n1000.png)

*Figure 1. Marginal HbA1c slope bias at n = 1,000 across simulation scenarios. Error bars represent ±1.96 MCSEs among converged, unflagged fits.*

- **Latent-class recovery:** Among converged, unflagged fits, higher mean ARI values were observed with increasing sample size. Across scenarios, mean ARI ranged from 0.541–0.608 at n = 200, 0.695–0.729 at n = 500, and 0.737–0.766 at n = 1,000.

- **Rare-class prevalence recovery:** Rare-class prevalence-distortion rates decreased from 48.1%–62.7% at n = 200 to 19.4%–32.4% at n = 1,000. Substantial prevalence distortion therefore persisted in a proportion of converged fits at the largest sample size.

![Class recovery and rare-class prevalence distortion across sample sizes](figures/class_recovery_by_sample_size.png)

*Figure 2. Overall class recovery (mean ARI) and rare-class prevalence distortion across sample sizes and simulation scenarios. Error bars represent ±1.96 MCSEs. ARI was evaluated among converged, unflagged fits; distortion rates were evaluated among all converged fits. Results at n = 100 were omitted because the minimum class-size criterion prevented fitting in 70.8%–75.8% of replicates, leaving only 1–8 valid fits per scenario.*


### Sensitivity to stronger outcome dependence

At n = 500, additional simulations investigated stronger outcome-dependent observation (φ = 0.60 and φ = 1.00), using 60 replications per setting.

Marginal HbA1c slope bias increased from +0.00209 percentage points/year at φ = 0.30 to +0.00460 at φ = 0.60 and +0.00947 at φ = 1.00. Conditional mean ARI values were 0.695, 0.620, and 0.681, respectively, without a consistent trend in class recovery.

The sensitivity results are archived as replicate-level CSVs in [`results/replicates/sensitivity/`](results/replicates/sensitivity/). Detailed findings and their Monte Carlo uncertainty are reported in the [ADEMP report](docs/simulation_study_report.md).
 
**Key finding:** Across the main simulation scenarios, higher conditional mean ARI values and lower rare-class prevalence-distortion rates were observed with increasing sample size. Nevertheless, numerical convergence did not ensure accurate rare-class prevalence estimation. At n = 1,000, additional outcome-dependent observation was associated with increased marginal HbA1c slope bias, while the difference in conditional mean ARI between S1 and S3 was small relative to Monte Carlo uncertainty.

Full results: [ADEMP performance table](results/summary/ademp_performance_table.csv) and [convergence and class-recovery summary](results/summary/verified_main_summary.csv).

## Reproduce the public results

From the repository's root directory in RStudio, run:

```r
source("scripts/reproduce_ademp_public.R")
```

Or, if `Rscript` is available in your terminal:

```sh
Rscript scripts/reproduce_ademp_public.R
```

The base-R verification script reproduces the 16 main simulation settings (1,920 replications) and verifies all 33 columns of the archived ADEMP performance table. Reproduced outputs are written to `reproduced/`, leaving the original files unchanged. Naive-model empirical standard errors and MCSEs, which were not populated in the original summary table, are calculated separately and saved in `reproduced/naive_uncertainty_separate.csv`.

The additional sensitivity analyses are archived as replicate-level results but are not included in this automated verification workflow. Their performance measures can be recalculated independently from the archived CSVs.

## Repository guide

| Location | Contents |
| --- | --- |
| [`R/`](R/) | Simulation functions and public generating reference values |
| [`scripts/`](scripts/) | Simulation workflows, ADEMP verification, and figure generation |
| [`results/summary/`](results/summary/) | Main ADEMP and class-recovery tables |
| [`results/replicates/main/`](results/replicates/main/) | All 16 archived scenario–sample-size blocks |
| [`results/replicates/sensitivity/`](results/replicates/sensitivity/) | Stronger outcome-dependence sensitivity runs |
| [`figures/`](figures/) | Three figures derived from simulation results |
| [`docs/simulation_study_report.md`](docs/simulation_study_report.md) | ADEMP design, evaluation measures, and methodology |

## Limitations

- **Conditional performance evaluation:** At n = 100, 70.8%–75.8% of generated replicates were excluded from JLCMM fitting under the minimum class-size criterion. Slope bias and ARI were evaluated among converged, unflagged fits, while rare-class prevalence distortion was assessed among all converged fits. Performance comparisons were therefore conditional on the retained subsets.
- **Monte Carlo precision:** The main simulations included 120 replications per setting and the sensitivity analyses included 60. Precision was limited for some performance comparisons, particularly where few valid fits remained, as quantified by the reported MCSEs.
- **Class-label alignment:** Class labels were aligned using known generating slopes and proportions, which may have favoured smaller class-specific estimation errors. ARI was unaffected because it is invariant to label permutations.
- **Performance measures:** RMSE and confidence-interval coverage were not evaluated in the archived analysis.
- **Empirical calibration:** Calibration used 5,448 MIMIC-IV patients. A timestamp-processing issue excluded 15 additional eligible patients (0.27% of the 5,463-patient cohort); the original calibration was retained.

Further methodological and computational limitations are documented in the [ADEMP report](docs/simulation_study_report.md).

## Data access, reproducibility, and software

The main simulation performance analysis can be independently reproduced from the archived replicate-level results using the public verification script. The additional sensitivity results are also available as replicate-level CSVs, although they are not included in that automated workflow.

Regeneration of the original simulated datasets requires restricted empirical calibration parameters and censoring-time distributions. Recreating the MIMIC-IV calibration additionally requires authorised access to the source clinical data. The repository therefore supports independent reproduction of the archived performance analysis rather than complete regeneration of the original simulation study.

Clinical data source: [MIMIC-IV v3.1 (PhysioNet)](https://physionet.org/content/mimiciv/3.1/). JLCMM implementation: R [`lcmm` package](https://cran.r-project.org/package=lcmm). No restricted patient-level data or private RDS inputs are distributed.

**Author:** Dulsara Kahapolage · MSc Applied Statistics, University of Colombo, Sri Lanka.

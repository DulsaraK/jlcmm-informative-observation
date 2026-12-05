# JLCMM robustness to outcome-dependent HbA1c observation

**Independent simulation study · R · MIMIC-IV-calibrated · 1,920 main replicates**

## Motivation

This study originated from a clinical research question: whether longitudinal HbA1c data from a local diabetes clinic could be used to identify patient subgroups for targeted care. In the local clinic, patients with poorer glycaemic control were monitored more frequently, while stable patients were sometimes tested only annually.

This raised two methodological concerns before applying joint latent class mixed models (JLCMMs) to the clinic data: whether outcome-dependent testing could affect model estimates, and whether small but potentially important patient subgroups for targeted care could be reliably identified. To investigate these questions, a simulation study calibrated using MIMIC-IV data was designed.

## Research objectives

Joint latent class mixed models (JLCMMs) link longitudinal HbA1c trajectories and survival through latent classes, but do not explicitly model when HbA1c is measured.

This study investigated two questions:

1. **Primary:** How robust is JLCMM estimation when the probability of observing HbA1c depends on its underlying value? This was assessed by comparing convergence, marginal HbA1c slope bias, and class recovery between scenarios with and without outcome-dependent testing.
2. **Secondary:** How well are latent classes, particularly a rare class, recovered under selective observation and across sample sizes? This was assessed using adjusted Rand index (ARI) and rare-class proportion diagnostics across sample sizes.

Additional class-specific mortality perturbations were included to examine whether model performance changed under different survival settings.

Calibration used **MIMIC-IV v3.1** data from 5,448 patients with type 2 diabetes (56,937 HbA1c measurements). No patient-level data are included.

## Simulation design

- **Generating classes:** Proportions of **3.45%, 79.41%, and 17.14%** from a **three-class JLCMM fitted to MIMIC-IV**, treated as known in the simulation.
- **Sample sizes:** 100, 200, 500, 1,000; **120 replicates** per scenario–size combination (16 combinations).
- **Selective observation:** At potential monthly visits, the recording probability was `plogis(alpha_class + phi * scaled_underlying_HbA1c)`; baseline HbA1c was always recorded.
- **Mortality mechanism:** All scenarios included class-specific Weibull survival. S2 and S4 added class-specific hazard multipliers to assess performance under stronger mortality differences between classes.
- **Evaluation:** Multi-start fitting, class matching, convergence, adjusted Rand index (ARI), slope bias, and rare-class proportion diagnostics.

| Scenario | Outcome dependence (φ) | Additional class-specific mortality perturbation |
| --- | ---: | --- |
| S1 | 0 | No |
| S2 | 0 | Yes |
| S3 | 0.30 | No |
| S4 | 0.30 | Yes |

The scenarios form a **2 × 2 design**. Comparing **S1 vs S3** and **S2 vs S4** examines added outcome-dependent observation under two mortality settings. Comparing **S1 vs S2** and **S3 vs S4** examines sensitivity to the additional mortality perturbation.

All scenarios retain class-specific observation intercepts and Weibull survival, so φ = 0 does **not** imply fully noninformative observation.

**Detailed methodology:** [Simulation Study Design and Reporting (ADEMP Framework)](docs/simulation_study_report.md).

## Selected findings
- **Convergence was not sufficient to ensure unbiased trajectory estimation:** At **n = 1,000**, similar convergence rates (94.2% in S3 vs. 92.5% in S1) and conditional mean ARI values (0.747 vs. 0.753) were observed. The ARI difference was small relative to Monte Carlo uncertainty (MCSEs: 0.016 and 0.014), while marginal HbA1c slope bias changed from −0.0009 to +0.0041 percentage points/year.

![Mean marginal HbA1c slope bias across scenarios at n = 1,000](figures/marginal_slope_bias_n1000.png)

*Figure 1. Marginal HbA1c slope bias at n = 1,000 across simulation scenarios. Error bars represent ±1.96 MCSEs among converged, unflagged fits.*

- **Better class recovery was observed at larger sample sizes:** Across scenarios, mean ARI values increased from **0.541–0.608 at n = 200** to **0.695–0.729 at n = 500** and **0.737–0.766 at n = 1,000**, among converged, unflagged fits.

- **Lower rare-class prevalence distortion was observed at larger sample sizes:** Distortion rates decreased from **48.1%–62.7% at n = 200** to **19.4%–32.4% at n = 1,000**, although rare-class prevalence estimation remained imperfect.


![Class recovery and rare-class prevalence distortion across sample sizes](figures/class_recovery_by_sample_size.png)

*Figure 2. Overall class recovery (mean ARI) and rare-class prevalence distortion across sample sizes and simulation scenarios. Error bars represent ±1.96 MCSEs. ARI was evaluated among converged, unflagged fits; distortion rates were evaluated among all converged fits. Results at n = 100 were omitted because the minimum class-size criterion prevented fitting in 70.8%–75.8% of replicates, leaving only 1–8 valid fits per scenario.*


**Key finding:** Under the simulated observation mechanisms, convergence was frequently achieved, and better overall class recovery was observed with increasing sample size. However, convergence and favourable overall ARI did not guarantee unbiased trajectory estimation or accurate rare-class prevalence recovery. No clear difference in conditional mean ARI between S1 and S3 was established at n = 1,000.

Full results: [ADEMP performance table](results/summary/ademp_performance_table.csv) and [convergence and class-recovery summary](results/summary/verified_main_summary.csv).

## Reproduce the public results

From the repository's root directory in **RStudio**, run:

```r
source("scripts/reproduce_ademp_public.R")
```

Or, if `Rscript` is available in your terminal:

```sh
Rscript scripts/reproduce_ademp_public.R
```

The base-R script verifies **16 result files, 1,920 replicates, and all 33 archived ADEMP columns**. New files go to `reproduced/`; originals are unchanged. Tested successfully in RStudio on Windows.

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

- **Estimation and evaluation:** At n = 100, 70.8%–75.8% of replicates were not fitted to avoid unstable estimation in very small classes. ARI and slope bias were assessed among converged, unflagged fits, while rare-class distortion was assessed among all converged fits.
- **Empirical calibration:** The study analysed 5,448 MIMIC-IV patients. A timestamp-processing issue excluded 15 additional patients (0.27% of the cleaned cohort); the original calibration was retained.
- **Monte Carlo precision:** The 120 replications per setting limited precision for some performance comparisons, particularly where few valid fits remained. MCSEs were reported to quantify this uncertainty.

## Data access, reproducibility, and software

**The public performance analysis is reproducible.** The one-command workflow requires base R and the archived result CSVs; code for new full simulation runs requires separately accessed private calibration inputs. Recreating the original simulations and MIMIC-IV calibration requires credentialed data and private inputs, including empirical censoring times. This is **not** an end-to-end reproduction package.

Clinical data source: [MIMIC-IV v3.1 (PhysioNet)](https://physionet.org/content/mimiciv/3.1/). JLCMM implementation: R [`lcmm` package](https://cran.r-project.org/package=lcmm). No restricted patient-level data or private RDS inputs are distributed.

**Author:** Dulsara Kahapolage · MSc Applied Statistics, University of Colombo, Sri Lanka.

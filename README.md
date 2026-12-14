# Sampling Error in HUD's Scoring of Returns to Homelessness
**DOI:** [10.5281/zenodo.25215606](https://doi.org/10.5281/zenodo.25215606)

**A data-calibrated Monte Carlo evaluation**

HUD awards Continuums of Care (CoCs) competition points from their returns-to-homelessness rate (System Performance Measure 2), treating one year's observed rate as the CoC's true performance. But each rate comes from a finite cohort of people, so it carries sampling error, and that error is largest for small CoCs. This study measures how often sampling error, rather than performance, decides the points.

Using HUD's public SPM 2 data for about 385 CoCs per year (FY2018–FY2024), the study fits candidate models by maximum likelihood and the EM algorithm, calibrates a Monte Carlo simulation to the best-fitting model, and applies HUD's scoring rules to 5,000 simulated years where each CoC's true rate is known.

## Key findings

| Question | Result |
|---|---|
| **Change rule (FY2024–25):** how often is a CoC credited with improving when its true rate did not change? | **26%** of the time (12-month rate); **44%** for the smallest quarter of CoCs when either the 6- or 12-month rate counts. A one-sided z-test holds 5%. |
| How often is a real 1-point improvement credited? | About **half** the time, at every cohort size. |
| **Threshold rule (FY2026):** how often are the correct 12-month points awarded? | **84%** overall; **73%** for the smallest CoCs; **66%** for CoCs whose true rate is within 1 point of a cutoff. |
| Does a model-based rule (empirical Bayes, same single year of data) do better? | **No.** Accuracy is within 1 point of HUD's rule; it shifts errors onto small CoCs with genuinely strong performance. |

**Take-home:** one year of data per CoC is not enough to tell a small improvement from chance, or to place a CoC near a cutoff. The limit is the single year of data, not the simplicity of HUD's rule. Conclusions held across three sensitivity analyses.

## Methods at a glance

- **Exploration:** funnel plot with 95% and 99.8% control limits (Spiegelhalter, 2005); dispersion ratios across and within CoCs; year-to-year correlations.
- **Models:** binomial; beta-binomial (mean/precision form) and a size beta-binomial in which logit(μ) depends on log cohort size, fitted by `optim` (L-BFGS-B) with three convergence checks; K = 2–6 binomial mixtures by EM with multiple random starts. Selected by BIC and checked by parametric bootstrap (500 simulated data sets per model).
- **Simulation:** planned with ADEMP (Morris et al., 2019). Nested 6/12/24-month returns drawn as sequential binomials; true drops of 0, 1, 2 and 4 points; B = 5,000.
- **Rules compared:** HUD FY2024–25 change rule, one-sided two-proportion z-test, Fisher's exact test, HUD FY2026 thresholds, and a model-based (posterior) threshold rule refitted in every replication.
- **Validation:** simulated results match the normal-approximation and exact-binomial calculations; Monte Carlo standard error ≤ 0.07 points for every reported group result.
- **Sensitivity:** true rates from all 7 years, FY2024 only, and a four-group mixture as the data-generating model.

## Figures

| | |
|---|---|
| ![Funnel plot](output/figures/fig1_funnel.png) | ![Change rule](output/figures/fig2_change_rule.png) |
| ![Threshold rule](output/figures/fig3_threshold_rule.png) | |

## Repository layout

```
R/
  00_functions.R     shared functions: likelihoods, fit_bb(), em_binmix(), draw_cohort()
  01_read_data.R     read and clean SPM 2, FY2018–FY2024
  02_explore.R       dispersion, correlations, Figure 1
  03_fit_models.R    Table 1 (BIC by year) and Table 2 (fit check)
  04_true_rates.R    the answer key: each CoC's true rates
  05_simulate.R      RQ1 and RQ2 (Tables 4 and 5), validation, MCSE
  06_sensitivity.R   Table 6
  07_figures.R       Figures 2 and 3
  run_all.R          runs everything in order
data/                HUD System Performance Measures workbook (public)
output/tables/       every table as CSV
output/figures/      figures as PNG
report/              final report (PDF)
```

## How to run

Requires R (4.x) with `readxl`, `dplyr`, `tidyr`, `readr`, `ggplot2` and `scales`.

```r
# from the project root (open SRM620_returns.Rproj)
source("R/run_all.R")
```

The full run takes a few minutes. For a quick check, set `SRM_B=200` and `SRM_B_SENS=100` as environment variables. Seeds are fixed, so a full run reproduces the report's tables exactly.

## Data

HUD, *System Performance Measures Data since FY2015* (HUD Exchange). Public, CoC-level. No person-level data are used.

## Limits

Each person's outcome is modeled as an independent trial at the CoC's true rate, and true rates are held fixed across years to isolate sampling error. Case mix, real year-to-year drift, and returns not recorded in HMIS are outside the model. The report's Section 4 discusses each.

## Citation

Barnett, J. (2026). *Sampling error in HUD's scoring of returns to homelessness: A data-calibrated Monte Carlo evaluation* [Course project, SRM 620: Advanced Statistical Programming, University of Northern Colorado].

## AI use

I used Claude (Anthropic) as a thought partner. The research question and design decisions are mine. Claude helped with diagnostics and interpretation and wrote the R code, which I ran and checked; the scripts reproduce every table in the report from HUD's public file.

## License

Code: MIT. Report and written content: CC BY-NC 4.0.

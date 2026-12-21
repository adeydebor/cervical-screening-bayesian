# Racial and ethnic differences in up-to-date cervical cancer screening

**Bayesian logistic regression with posterior g-computation, 2024 BRFSS**

How far apart are racial and ethnic groups in being up to date with cervical cancer screening, and how much of the gap remains among insured and uninsured women? I fit the models in brms/Stan and report standardized probabilities and risk differences. Those answer the question on the scale people use, rather than as odds ratios.

![Standardized screening probabilities and risk differences by insurance](figures/fig1_screening_disparities.png)

## Data

- **Source:** [CDC Behavioral Risk Factor Surveillance System, 2024](https://www.cdc.gov/brfss/annual_data/annual_2024.html) public file (`LLCP2024.XPT`). It is not included here; set `BRFSS_FILE` to its path.
- **Population:** women aged 21 to 65 with an intact cervix in the 50 states and DC, with known screening status and race/ethnicity: 99,020 of 457,670 respondents (`output/00_flow_table.csv`).
- **Outcome:** up to date with screening, meaning a Pap test in the last 3 years or an HPV test in the last 5 (`_CRVSCRN = 1`).

## Methods

- **MM1:** race/ethnicity only.
- **MM2:** adds age group, census region and urban/rural status.
- **Sensitivity:** MM2 with broader priors.
- **Sub-analyses:** MM2 stratified by health insurance.
- **Survey weights:** the final weight enters each Bernoulli/logit model as a normalized likelihood weight. Design-based weighted prevalence (survey package) is reported as the descriptive benchmark.
- **Estimands:** posterior odds ratios, plus standardized probabilities from posterior g-computation over 1,000 draws, standardized to the weighted study population. Risk differences are against non-Hispanic White women.
- **Checks:** R-hat, effective sample size, divergences and LOO comparison.

## Results (adjusted model, MM2)

| Group | Standardized probability up to date (95% CrI) | Difference vs NH White, pp (95% CrI) |
|---|---|---|
| NH White | 70.9% (70.5 to 71.2) | reference |
| NH Black | 67.0% (66.2 to 67.7) | −3.9 (−4.8 to −3.1) |
| NH Other/Multiracial | 63.5% (62.1 to 64.9) | −7.4 (−8.9 to −5.9) |
| Hispanic | 61.1% (60.3 to 61.7) | −9.8 (−10.6 to −9.0) |
| NH Asian | 54.2% (53.0 to 55.2) | −16.7 (−18.0 to −15.5) |
| NH AIAN | 53.8% (51.0 to 56.6) | −17.1 (−19.9 to −14.3) |

**Insurance changes the picture for some groups but not others.** Among uninsured women, screening is low for everyone (47.1% for NH White women). The NH Black and Hispanic gaps are small with intervals that include zero: −2.4 pp (−6.4 to 1.5) and +0.2 pp (−2.0 to 2.7). The NH Asian and NH AIAN gaps stay at 16 to 18 points whether women are insured or not. That points to barriers beyond coverage for those groups.

**Diagnostics.** Every model converged: R-hat ≤ 1.005, bulk ESS ≥ 2,400 and no divergences (`output/02_convergence.csv`). Broader priors moved no estimate by more than 0.1 point. The adjusted model fits better by LOO (ΔELPD 739, SE 85).

## Run it

R 4.3 with brms (rstan backend), survey, posterior, loo, haven, dplyr, ggplot2 and patchwork (versions in `output/session_info.txt`).

```bash
BRFSS_FILE=data/LLCP2024.XPT Rscript R/cervical_screening_bayesian.R
```

Model fits are cached to `output/model_fits.rds`, which is large and kept out of version control.

## Limitations

- **Narrow intervals:** weights enter as a pseudo-likelihood without strata or PSU, so the credible intervals are somewhat too narrow. The design-based prevalence in `output/01_*.csv` is the benchmark.
- **Self-report:** screening status is self-reported, and the survey is cross-sectional.
- **Not causal:** group differences are descriptive. Race/ethnicity stands in for structural exposures, not biology.

---
Deborah I. Adeyemi, MPH · PhD candidate, Epidemiology & Translational Science, UCSF

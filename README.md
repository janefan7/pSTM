# A Tutorial on Population State-Transition Models in R: Modeling Open Populations by Age and Calendar Year

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.5](https://img.shields.io/badge/R-%E2%89%A5%204.5-276DC3.svg)](https://www.r-project.org/)
<!-- ZENODO DOI BADGE -->

R code for a population state-transition model (pSTM): the cohort (Markov) model you already know, extended to an open population indexed by age and calendar year, with births, aging, and an initial population that is consistent with the model's own dynamics.

The case study is a population version of the Sick-Sicker model (Healthy, Sick, Sicker, Dead), parameterized with US Census Bureau projections of population, births, and mortality for 2023-2100.

## Why population models?

Many policy questions concern populations rather than cohorts. A cohort model follows one group as it ages; a pSTM follows every age class in every calendar year, so it can answer questions a cohort model cannot:

- **Burden in a future year.** How many people will have the disease in 2050 or 2100? Under the standard of care, crude prevalence of the Sicker state rises from 1.70% in 2023 to 4.52% in 2100.
- **Benefits to people not yet born.** A pSTM counts the cases an intervention averts among everyone alive in each year, including people born after it starts. In the case study, a treatment that slows progression averts about 26 million incident cases from 2023 to 2099.
- **Separating aging from rising risk.** Of the 2.82 percentage-point rise in crude prevalence, 93% is due to rising age-specific prevalence and 7% to population aging.

The case study also shows that three modeling choices that are inconsequential or invisible in a cohort model can materially change population projections:

1. **Competing risks at the oldest ages.** The conditional-on-surviving shortcut understates the probability of disease onset by 17.3% at age 100+.
2. **A model-consistent initial population.** Starting with Sick and Sicker shares that rise linearly with age gives a crude prevalence of 6.36% in 2023 that keeps falling until 2070. A burn-in avoids this artifact.
3. **State-specific mortality consistent with all-cause mortality.** Applying Census all-cause mortality to the Healthy state and scaling it up by hazard ratios for the Sick and Sicker states produces 26% more deaths in 2023 than the Census implies, about 22 million of the 82 million gap with the Census population in 2100.

![Crude prevalence of the Sicker state by strategy](figs/crude_prev.png)

*Crude prevalence of the Sicker state under the standard of care and the treatment, 2023-2100. Produced by `analysis/pSTM.R`.*

## What you get

- A 4-dimensional transition probability array, `a_P[from, to, age, year]`, built from rates with a competing risks formulation.
- Births entering the youngest age class each year, and an open 100+ age class that keeps its survivors.
- A burn-in that generates an initial population health-state distribution consistent with the model's dynamics.
- Exact person-time at risk for incidence rates.
- Crude, age-specific, and age-adjusted (2000 US Standard Population) prevalence and incidence; birth cohort- and period-specific survival; and restricted life expectancy, overall and by health state.
- Plain base R with explicit loops that mirror the equations in the paper. The burn-in and both strategies run in under a second.

## Quick start

1. Clone or download the repository, then open `pSTM.Rproj` in RStudio (or set the working directory to the repository root). Run every script from the root.
2. Install the package versions used in the tutorial. `renv::restore()` installs everything listed in `renv.lock`, including the `hexamap` package used for the hexagon maps (installed from GitHub; see [Citation, license, and support](#citation-license-and-support) if it fails).

   ```r
   install.packages("renv")
   renv::restore()
   ```

3. Run the scripts in this order:

   ```r
   source("analysis/pSTM.R")                # model, outcomes, and figures
   source("analysis/pSTM_checks.R")         # model checks reported in the paper
   source("analysis/pSTM_initialization.R") # burn-in vs. linear initialization
   ```

   `pSTM.R` takes a few seconds, most of it drawing figures, and saves the figure above to `figs/crude_prev.png`. The other two scripts reuse its objects and take under a second each.

**Repository contents**

- `R/functions.R`: functions to build the transition probability arrays with competing risks, run the pSTM, run the burn-in, and compute epidemiological outcomes.
- `analysis/pSTM.R`: data, parameters, model runs for both strategies, outcomes, and figures (sources `R/functions.R`).
- `analysis/pSTM_checks.R`: conditional-on-surviving vs. competing risks, burn-in length, demographic validation, and reconciliation of state-specific and all-cause mortality.
- `analysis/pSTM_initialization.R`: compares the burn-in initial state matrix with two alternatives (linear with age; linear with age rescaled so that the 2023 Sick and Sicker shares match the burn-in).
- `data-raw/`:
  - `births.csv`: births from US Census Bureau projections, 2023-2100.
  - `mort rate.csv`: age-specific mortality rates from US Census Bureau projections, 2023-2100.
  - `pop.csv`: population counts from US Census Bureau projections, 2023-2100.
  - `std2000.csv`: 2000 US Standard Population weights for age standardization, using the 24 age groups defined by the Centers for Disease Control and Prevention and National Center for Health Statistics Master List.
- `figs/`: figures saved by the scripts (only `crude_prev.png`, shown in this README, is tracked in git)

## From the paper to the code

| Paper | Topic | Code |
|---|---|---|
| Section 2, Eqs. (1)-(3) | Births, aging, open 100+ class | `f_run_pop_model()` in `R/functions.R` |
| Section 3, Eq. (4) | Competing risks transition probabilities | `f_create_transition_array()` |
| Section 3.2 | Comparison with the conditional-on-surviving construction | `pSTM_checks.R`, section 03 |
| Section 4, Eqs. (5)-(9) | Initial conditions and burn-in | `f_burn_in()`; `pSTM_checks.R`, section 04 |
| Section 5.1 | Total population by year | `pSTM.R`, section 06.1; `pSTM_checks.R`, section 05 |
| Section 5.2, Eq. (10) | Crude, age-specific, and age-adjusted prevalence | `f_outcomes()`, `f_create_m_G()`, `f_age_adjust()` |
| Section 5.3, Eqs. (11)-(12) | Incident cases and exact person-time | `f_outcomes()`, `f_py_exact()` |
| Sections 5.4-5.5, Eqs. (13)-(14) | Survival and restricted life expectancy | `f_outcomes()`, `f_run_pop_model_synthetic()` |
| Section 6 | Case study: inputs, parameters, results, figures | `pSTM.R` (Kitagawa decomposition in section 06.4) |
| Appendix E | Reconciling state-specific and all-cause mortality | `pSTM_checks.R`, section 06 |
| Appendix Figure F.2 | Burn-in vs. linear initialization | `pSTM_initialization.R` |

## Adapt it to your problem

- [ ] **States and transitions.** Edit `v_names_states`, `v_names_alive`, and `v_birth_state` in `pSTM.R` and the rates in `f_create_transition_array()`. Keep the competing risks formulation (Eq. 4).
- [ ] **Another country or region.** Replace `pop.csv`, `births.csv`, and `mort rate.csv` in `data-raw/` with population counts, births, and age-specific mortality by calendar year, in the same layout; replace `std2000.csv` if you standardize to a different population.
- [ ] **Age range, horizon, or cycle length.** Change `n_age_min`, `n_age_max`, `n_year_min`, and `n_year_max` in `pSTM.R`. For a cycle shorter than one year, set `n_t_cycle_length` and supply age classes and demographic inputs on the same time step (Section 2).
- [ ] **Costs and utilities.** Attach state rewards to the population trace and discount them as described in Appendix C.
- [ ] **Migration.** Add net migration by age, state, and year to the population update as described in Appendix A.
- [ ] **Check the result.** Rerun `analysis/pSTM_checks.R`: transition probabilities must lie in [0, 1] with rows summing to 1, the burn-in must converge, the population must account for every birth and death, and the projected population should track your demographic inputs.

## Learn more

This tutorial builds on two earlier tutorials on cohort state-transition models in R, written within the Decision Analysis in R for Technologies in Health (DARTH) workgroup:

- Alarid-Escudero F, Krijkamp E, Enns EA, et al. An Introductory Tutorial on Cohort State-Transition Models in R Using a Cost-Effectiveness Analysis Example. *Med Decis Making*. 2023;43(1):3-20. [doi:10.1177/0272989X221103163](https://doi.org/10.1177/0272989X221103163). Code: [DARTH-git/cohort-modeling-tutorial-intro](https://github.com/DARTH-git/cohort-modeling-tutorial-intro).
- Alarid-Escudero F, Krijkamp E, Enns EA, et al. A Tutorial on Time-Dependent Cohort State-Transition Models in R Using a Cost-Effectiveness Analysis Example. *Med Decis Making*. 2023;43(1):21-41. [doi:10.1177/0272989X221121747](https://doi.org/10.1177/0272989X221121747). Code: [DARTH-git/cohort-modeling-tutorial-timedep](https://github.com/DARTH-git/cohort-modeling-tutorial-timedep).

## Citation, license, and support

<!-- PREPRINT / ARTICLE CITATION -->

Fan J, Krijkamp E, Jalal H, Pechlivanoglou P, Goldhaber-Fiebert JD, Alarid-Escudero F. 2026. A Tutorial on Population State-Transition Models in R: Modeling Open Populations by Age and Calendar Year. medRxiv. doi: 10.64898/2026.12.23.26371315.

To cite the code, use the metadata in [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button reads it). Version 0.1.1 accompanies the submitted manuscript.

**Authors.** Jane Fan, Eline Krijkamp, Hawre Jalal, Petros Pechlivanoglou, Jeremy D. Goldhaber-Fiebert, Fernando Alarid-Escudero.

**Installing hexamap.** If `renv::restore()` cannot install `hexamap`, install it directly with `renv::install("CISNET-COBRAS/hexamap")`. An HTTP 401 error usually means an expired `GITHUB_PAT` in your `~/.Renviron`; remove or renew it and retry.

**License.** MIT; see [`LICENSE`](LICENSE).

**Funding.** Jane Fan is supported by grant number 5T32CA282026-03 from the National Cancer Institute. Fernando Alarid-Escudero is supported by National Cancer Institute (NCI) grants U01CA265750, U01CA319117, U01CA319219, and U01CA319218 as part of the Cancer Intervention and Surveillance Modeling Network (CISNET). Fernando Alarid-Escudero and Jeremy D. Goldhaber-Fiebert are supported by the National Institute on Drug Abuse (NIDA) grant R37DA015612. Jeremy D. Goldhaber-Fiebert is supported by NIDA grant R01DA064386.

**Questions and issues.** Please open an issue on the [GitHub issue tracker](https://github.com/janefan7/pSTM/issues), with the script, the line, and the error message or unexpected output.

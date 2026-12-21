# A Tutorial on Population State-Transition Models in R: Modeling Open Populations by Age and Calendar Year
This GitHub repository contains the R code accompanying the tutorial on population state-transition models (pSTMs), using a population version of the previously published Sick-Sicker model parameterized with demographic projections from the US Census Bureau, 2023-2100. The preprint of the tutorial can be found at the following link:

[INSERT PREPRINT LINK]

## Repository structure

- `R/` houses the `functions.R` script which contains the main functions used for the pSTM, including creating transition probability arrays using the competing risks formulation, running the matrix implementation of the pSTM, obtaining an initial health-state distribution consistent with the model's own transition dynamics using a burn-in, and computing epidemiological outcomes (e.g., crude, age-specific, and age-adjusted prevalence and incidence, survival, and restricted life expectancy).
- `analysis/` contains the following R scripts:
  - `pSTM.R`: model specifications, parameter definitions, model implementation, outcome calculations, and visualizations, sourcing the functions script
  - `pSTM_checks.R`: model checks as reported in the manuscript (conditional-on-surviving vs. competing risks formulation, burn-in length, demographic validation, state-specific and all-cause mortality reconciliation)
  - `pSTM_initialization.R`: comparison of the burn-in initial state matrix with two alternative initializations (1. Linear with age, 2. Linear with age rescaled so that the 2023 shares of the Sick and Sicker states match that of the burn-in)
- `data-raw/` contains the following data files:
  - `births.csv`: Births from US Census projections, 2023-2100
  - `mort rate.csv`: Age-specific mortality rates from US Census projections, 2023-2100
  - `pop.csv`: Population counts from US Census projections, 2023-2100
  - `std2000.csv`: 2000 US Standard Population weights for age standardization, using the 24 age groups as defined by the Centers for Disease Control and Prevention and National Center for Health Statistics Master List 

## How to get started 

```r
# 1. Clone the repository (or download it as a ZIP from GitHub) and open `pSTM.Rproj` in RStudio, 
# or set the working directory to the repository's root folder.

# 2. Install the package versions used by the tutorial
install.packages("renv")
renv::restore()

# 3. Run the population state-transition model in the `pSTM.R` script
```

## How to cite this code

## Manuscript authors
- Jane Fan
- Eline Krijkamp
- Hawre Jalal
- Petros Pechlivanoglou
- Jeremy D. Goldhaber-Fiebert
- Fernando Alarid-Escudero


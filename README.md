# A Tutorial on Population State-Transition Models and their Implementation in R
This GitHub repository contains the R code accompanying the tutorial on population state-transition models (pSTMs), using a population version of the previously published Sick-Sicker model parameterized with demographic projections from the US Census Bureau, 2023-2100. The preprint of the tutorial can be found at the following link:

[INSERT PREPRINT LINK]

## Repository structure

- `R/` houses the `functions.R` script which contains the main functions used for the pSTM, including creating transition probability arrays using the competing risks formulation, running the matrix implementation of the pSTM, obtaining an initial health-state distribution consistent with the model's own transition dynamics using a burn-in, and computing epidemiological outcomes (e.g., crude, age-specific, and age-adjusted prevalence and incidence, survival, and restricted life expectancy).
- `analysis/` has the analysis script (`pSTM.R`), which contains model specifications, parameter definitions, model implementation, outcome calculations, and visualizations, sourcing the functions script.
- `data-raw/`:  Contains the following data files:
  - `births.csv`: Births from US Census projections, 2023-2100
  - `mort rate.csv`: Age-specific mortality rates from US Census projections, 2023-2100
  - `pop.csv`: Population counts from US Census projections, 2023-2100
  - `std2000.csv`: 2000 US Standard Population weights for age standardization, using the 24 age groups as defined by the Centers for Disease Control and Prevention and National Center for Health Statistics Master List 

# How to get started 
#@Jane: I would suggest to add a very short guide on how a user can run your code
This project uses `renv` to save package versions.
After cloning, open the project in R and run:
```r
install.packages("renv")
renv::restore()
```

## License 
#@Jane: please make sure you add a license before you publish your GitHub in which you tell the user what they can do with it. Most comment is the MIT or GLP3 or GPL2

## Cite this code 
#@Jane: they can cite the paper, but you can also consider adding a release of the code - snapshot and allow the code to be cited etc. 

# Acknowledgement 
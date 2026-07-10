################################################################################
######  Population State-Transition Models (pSTMs): The Sick-Sicker Model  #####
######  A Matrix Implementation  ###############################################
################################################################################

# Jane Fan, MPH (1)
# Fernando Alarid-Escudero, PhD (2) 

# Affiliations: 	
# 1 Department of Epidemiology and Population Health, Stanford University School
#   of Medicine, Stanford, California, USA
# 2 Department of Health Policy, School of Medicine, and Stanford Health Policy, 
#   and Freeman-Spogli Institute for International Studies, Stanford University, 
#   Stanford, California, USA

################################################################################

#******************************************************************************
### MATRIX POPULATION POLICY STATE-TRANSITION MODEL ####
#******************************************************************************

# Clear memory (removes all the variables from the workspace)
rm(list = ls()) 

#******************************************************************************
# 01 Load packages ------------------------------------------------------------
#******************************************************************************

library(dplyr)
library(ggplot2)
library(scales) #for pretty_breaks
library(tidyr)
library(stringr)

#******************************************************************************
# 02 Load data ----------------------------------------------------------------
#******************************************************************************
# Population, birth, and mortality rate projections from the US Census Bureau
pop <- read.csv("/Users/janefan/Desktop/pop.csv")
births <- read.csv("/Users/janefan/Desktop/births.csv")
mort_rate <- read.csv("/Users/janefan/Desktop/mort rate.csv")

# Format population count data
pop_final <- pop %>%
  group_by(YEAR) %>%
  summarise(across(POP_0:POP_100, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  select(YEAR, POP_0:POP_100) %>%
  rename(year = YEAR) %>%
  pivot_longer(cols = starts_with("POP_"), names_to = "age", values_to = "population") %>%
  mutate(age = as.integer(str_remove(age, "POP_"))) %>%
  subset(year > 2022)

# Format birth data
births_final <- births %>% 
  group_by(YEAR) %>%
  summarise(BIRTHS = sum(BIRTHS, na.rm = TRUE), .groups = "drop") %>%
  select(YEAR, BIRTHS) %>%
  rename(year = YEAR, births = BIRTHS)

# Format mortality rate data
mort_final <- mort_rate %>%
  group_by(YEAR) %>%
  summarise(across(ASDR_0:ASDR_100, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  select(YEAR, ASDR_0:ASDR_100) %>%
  rename(year = YEAR) %>%
  pivot_longer(cols = starts_with("ASDR_"), names_to = "age", values_to = "mort_rate") %>%
  mutate(age = as.integer(str_remove(age, "ASDR_")))

#******************************************************************************
# 03 Input model parameters ---------------------------------------------------
#******************************************************************************
## General setup --------------------------------------------------------------
n_age_min     <- 0                        # Min age
n_age_max     <- 100                      # Max age
n_year_min    <- 2023                    # Min year
n_year_max    <- 2100                    # Max year
v_names_years <- c(n_year_min:n_year_max) # Names of calendar years
n_years       <- length(v_names_years)    # Number of calendar years
n_cycles      <- n_years                  # Number of cycles

#* Age labels 
v_names_ages  <- paste0(c(n_age_min:n_age_max), "_yo")
n_ages        <- length(v_names_ages)                  # Number of ages

#* 4 health states of the model
v_names_states <- c("H",  # Healthy (H)
                    "S1", # Sick (S1)
                    "S2", # Sicker (S2)
                    "D")  # Dead (D)
n_states <- length(v_names_states)   # Number of health states 

## Disease parameters ---------------------------------------------------------
### Transition rates (annual) and hazard ratios (HRs) ----
r_HS1  <- 0.15  # constant annual rate of becoming Sick when Healthy
r_S1H  <- 0.5   # constant annual rate of becoming Healthy when Sick
r_S1S2 <- 0.105 # constant annual rate of becoming Sicker when Sick
hr_S1  <- 3     # hazard ratio of death in Sick vs Healthy 
hr_S2  <- 10    # hazard ratio of death in Sicker vs Healthy 

### Effectiveness of treatment ----
hr_S1S2_Trt <- 0.6  # hazard ratio of becoming Sicker when Sick under treatment

# Uncomment if you want/need rates that vary with age and year
# # Rate of disease onset
# m_r_HS1 <- matrix(r_HS1, n_ages, n_years) 
# # Recovery rate
# m_r_S1H <- matrix(r_S1H, n_ages, n_years) 
# # Disease progression rate
# m_r_S1S2 <- matrix(r_S1S2, n_ages, n_years)  
# # Probability of disease onset
# m_p_HS1 <- 1 - exp(-v_m_HS1)
# # Recovery rate
# m_p_S1H <- 1 - exp(-v_m_S1H)
# # Disease progression rate
# m_p_S1S2 <- 1 - exp(-v_m_S1S2)

#* Mortality rate for Healthy individuals in the US (background mortality)
m_r_death_H <- matrix(data     = mort_final$mort_rate,
                      nrow     = n_ages, 
                      ncol     = n_years, 
                      dimnames = list(v_names_ages, v_names_years))

#* Compute mortality rates for Sick and Sicker individuals
m_r_death_S1 <- m_r_death_H * hr_S1 # Age-specific mortality rate in the Sick state 
m_r_death_S2 <- m_r_death_H * hr_S2 # Age-specific mortality rate in the Sicker state 

#******************************************************************************
# 04 Population Distribution --------------------------------------------------
#******************************************************************************
# Hypothetical age distribution of Healthy individuals in 2023
v_p_H_ages_2023 <- c(rep(1, 10), 
                     seq(1, 0.20, length.out = (n_ages - 10)))
# Hypothetical age distribution of Sick individuals in 2023
v_p_S1_ages_2023 <- c(rep(0, 10), 
                      0.8*(1 - seq(1, 0.20, length.out = (n_ages - 10))))
# Hypothetical age distribution of Sicker individuals in 2023
v_p_S2_ages_2023 <- c(rep(0, 10), 
                      0.2*(1 - seq(1, 0.20, length.out = (n_ages - 10))))

# Make sure all rows sum to 1
rowSums(cbind(v_p_H_ages_2023,
              v_p_S1_ages_2023,
              v_p_S2_ages_2023))

# Data frame for hypothetical age distribution of the population by disease status
df_status_2023 <- data.frame(Age = 0:(n_ages - 1),
                             Healthy = v_p_H_ages_2023,
                             Sick = v_p_S1_ages_2023,
                             Sicker = v_p_S2_ages_2023) %>%
  pivot_longer(cols = c(Healthy, Sick, Sicker),
               names_to = "Disease_Status",
               values_to = "Proportion")

# Plot hypothetical proportion of the population based on disease status
ggplot(df_status_2023,
       aes(x = Age, y = Proportion, colour = Disease_Status)) +
  geom_point(size = 1.8) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "Proportion of the Population by Disease Status",
       x = "Age",
       y = "Proportion",
       colour = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Data frame with age distribution of the US population in 2023
df_pop <- pop_final %>%
  filter(year == 2023) %>%
  mutate(age = as.factor(age))

# Plot the distribution of the US population by age in 2023
ggplot(df_pop, aes(x = age, 
                   y = population)) + 
  geom_bar(stat = "identity", fill = "steelblue3") +
  theme_classic() +
  scale_x_discrete(breaks = scales::pretty_breaks(n = 20)) +
  labs(title = "Distribution of the US Population by Age in 2023",
       x = "Age", 
       y = "Population Count")

# Vector of 2023 US population counts
v_pop_age_2023 <- df_pop$population

# Births by year in the US
v_newborns <- matrix(data = births_final$births, 
                     nrow = 1, 
                     ncol = n_years, 
                     dimnames = list("newborns", v_names_years))

#******************************************************************************
# 05 Population Matrices -----------------------------------------------------
#******************************************************************************
### Initial state matrix ----
#* Age-specific health state distribution in the first year 
m_init <- cbind(H = v_pop_age_2023*v_p_H_ages_2023, 
                S1 = v_pop_age_2023*v_p_S1_ages_2023, 
                S2 = v_pop_age_2023*v_p_S2_ages_2023, 
                D = 0)

## Function to create transition probability array using competing risks formulation
create_transition_array <- function(hr_S1S2 = 1){
  
  # Initialize transition probability array
  a_P <- array(0,
               dim = c(n_states, n_states, n_ages, n_years),
               dimnames = list(v_names_states, v_names_states, v_names_ages,
                               v_names_years))
  
  # From H
  m_tot_rate_H <- r_HS1 + m_r_death_H # total rate of exiting H
  a_P["H","H",,] <- exp(-m_tot_rate_H)
  a_P["H","S1",,] <- (r_HS1 / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
  a_P["H","D",,] <- (m_r_death_H / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
  
  # From S1
  r_S1S2_hr <- r_S1S2 * hr_S1S2
  m_tot_rate_S1 <- r_S1H + r_S1S2_hr + m_r_death_S1 # total rate of exiting S1
  a_P["S1","H",,] <- (r_S1H / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
  a_P["S1","S1",,] <- exp(-m_tot_rate_S1)
  a_P["S1","S2",,] <- (r_S1S2_hr / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
  a_P["S1","D",,] <- (m_r_death_S1 / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
  
  # From S2
  a_P["S2","S2",,] <- exp(-m_r_death_S2)
  a_P["S2","D",,]  <- 1 - exp(-m_r_death_S2)
  
  # From D (absorbing state)
  a_P["D","D",,] <- 1
  
  return(a_P)
}

# Create transition arrays for Standard of Care (SoC) and treatment
a_P_SoC <- create_transition_array(hr_S1S2 = 1)
a_P_Trt <- create_transition_array(hr_S1S2 = hr_S1S2_Trt)

#******************************************************************************
# 06 Run Matrix Population STM ------------------------------------------------
#******************************************************************************
run_pop_model <- function(a_P){
  
  # Initialize population array
  a_M <- array(NA, 
               dim = c(n_ages, n_states, n_years),
               dimnames = list(v_names_ages, v_names_states, v_names_years))
  
  #* Store the initial state matrix in the first row of the population trace array
  a_M[, , 1] <- m_init
  
  # Initialize matrix for number of incident cases of S2
  m_new_S2 <- matrix(0, nrow = n_ages, ncol = n_years,
                     dimnames = list(v_names_ages, v_names_years))
  
  # Initialize matrix for number of individuals at risk for S2
  m_at_risk <- matrix(0, nrow = n_ages, ncol = n_years,
                     dimnames = list(v_names_ages, v_names_years))
  
  # Simulation loop, for years 2 to n_years (year+1)
  for (year in 1:(n_years - 1)){ # year <- 1
    
    # Update influx into population at 1st age (age 0)
    a_M[1, "H", year + 1] <- v_newborns[year + 1] # New individuals assumed to be born Healthy
    a_M[1, "S1", year + 1] <- 0
    a_M[1, "S2", year + 1] <- 0
    a_M[1, "D", year + 1] <- 0
    
    # Simulation loop, for ages 1 to n_ages
    for (a in 1:(n_ages - 1)){ # a <- 1
      
      # Obtain population trace array
      a_M[a + 1, , year + 1] <- a_M[a, , year] %*% a_P[, , a, year]
      
      # Obtain matrix of incident S2 cases by age and year
      m_new_S2[a, year + 1] <- a_M[a, "S1", year] * a_P["S1", "S2", a, year]
      
      # Obtain matrix of population at risk for S2 by age and year
      m_at_risk[a, year + 1] <- a_M[a, "H", year] + a_M[a, "S1", year]
    }
  }
  
  # Compute age-specific incidence
  m_age_inc_S2 <- m_new_S2 / m_at_risk
  
  # Compute crude incidence
  crude_inc_S2 <- colSums(m_new_S2) / colSums(m_at_risk)
  
  # Return results in a list
  list(a_M = a_M,
       m_new_S2 = m_new_S2,
       m_at_risk = m_at_risk,
       m_age_inc_S2 = m_age_inc_S2,
       crude_inc_S2 = crude_inc_S2)
}

# Run the population STM under SoC and treatment
res_SoC  <- run_pop_model(a_P_SoC)
res_Trt <- run_pop_model(a_P_Trt)

# State occupancy matrices under SoC by age and year
m_H_SoC  <- res_SoC$a_M[, "H", ] # Healthy state
m_S1_SoC <- res_SoC$a_M[, "S1", ] # Sick state S1
m_S2_SoC <- res_SoC$a_M[, "S2", ] # Sicker state S2
m_D_SoC  <- res_SoC$a_M[, "D", ] # Dead state

# Matrix of the total population alive under SoC by age and year
m_Pop_SoC <- m_H_SoC + m_S1_SoC + m_S2_SoC

# State occupancy matrices under treatment by age and year
m_H_Trt  <- res_Trt$a_M[, "H", ] # Healthy state
m_S1_Trt <- res_Trt$a_M[, "S1", ] # Sick state S1
m_S2_Trt <- res_Trt$a_M[, "S2", ] # Sicker state S2 
m_D_Trt  <- res_Trt$a_M[, "D", ] # Dead state

# Matrix of the total population alive under treatment by age and year
m_Pop_Trt <- m_H_Trt + m_S1_Trt + m_S2_Trt

#******************************************************************************
# 07 Outcomes -----------------------------------------------------------------
#******************************************************************************
## Crude prevalence of S2
# Under SoC
crude_prev_S2_SoC <- colSums(m_S2_SoC) / colSums(m_Pop_SoC)
# Under treatment
crude_prev_S2_Trt <- colSums(m_S2_Trt) / colSums(m_Pop_Trt)

## Age-specific prevalence of S2 by year
# Under SoC
m_age_prev_S2_SoC <- m_S2_SoC/m_Pop_SoC
# Under treatment
m_age_prev_S2_Trt <- m_S2_Trt/m_Pop_Trt

## Age-specific incidence of S2 by year
# Under SoC
m_age_inc_S2_SoC  <- res_SoC$m_age_inc_S2
# Under treatment
m_age_inc_S2_Trt <- res_Trt$m_age_inc_S2

## Age-adjusted prevalence and incidence of S2
# Weights for 2000 US Standard Population
std2000 <- data.frame(age_group = c("Under 1 year", "1 year", "2-4 years", 
                                    "5 years", "6-8 years", "9 years", "10-11 years", 
                                    "12-14 years", "15-17 years", "18-19 years", 
                                    "20-24 years", "25-29 years", "30-34 years", 
                                    "35-39 years", "40-44 years", "45-49 years",
                                    "50-54 years", "55-59 years", "60-64 years", 
                                    "65-69 years","70-74 years", "75-79 years", 
                                    "80-84 years", "85+ years"),
                      weight = c(0.013818, 0.013687, 0.041630, 0.014186,
                                 0.042966, 0.015380, 0.030069, 0.042963,
                                 0.043035, 0.029133, 0.066478, 0.064530,
                                 0.071044, 0.080762, 0.081851, 0.072118,
                                 0.062716, 0.048454, 0.038793, 0.034264,
                                 0.031773, 0.027000, 0.017842, 0.015508))

# Function to compute age-adjusted prevalence and incidence
age_adjusted_prev_inc <- function(H, S1, S2, m_new_S2, m_at_risk, std2000) {
  
  # Convert ages to numeric
  ages <- as.numeric(gsub("_yo", "", rownames(H)))
  
  # Create age groups as defined by SEER from the 2000 US Standard Population
  age_group <- cut(ages,
                   breaks = c(-1, 0, 1, 4, 5, 8, 9, 11, 14, 17, 19, 24, 29, 34, 
                              39, 44, 49, 54, 59, 64, 69, 74, 79, 84, Inf),
                   labels = std2000$age_group,
                   right = TRUE)
  
  # Function to collapse ages into SEER-defined age groups
  ages_to_groups <- function(mat) {
    out <- rowsum(mat, group = age_group, reorder = FALSE)
    out[std2000$age_group, , drop = FALSE]
  }
  
  # Matrix of age group-specific counts by year
  m_H_g       <- ages_to_groups(m_H) # Healthy individuals
  m_S1_g      <- ages_to_groups(m_S1) # Sick individuals
  m_S2_g      <- ages_to_groups(m_S2) # Sicker individuals
  m_new_S2_g  <- ages_to_groups(m_new_S2) # New S2 cases
  m_at_risk_g <- ages_to_groups(m_at_risk) # At-risk individuals for S2 
  
  # Matrix of population alive by age group and year
  m_pop_g <- m_H_g + m_S1_g + m_S2_g
  
  # Age group-specific prevalence of S2 by year
  m_age_prev_S2 <- m_S2_g / m_pop_g
  
  # Age group-specific incidence of S2 by year
  m_age_inc_S2 <- m_new_S2_g / m_at_risk_g
  
  # Compute age-adjusted prevalence and incidence using weights from standard population
  adj_prev_S2 <- colSums(m_age_prev_S2 * std2000$weight)
  adj_inc_S2  <- colSums(m_age_inc_S2  * std2000$weight)
  
  # Return results in a list
  list(adj_prev_S2 = adj_prev_S2, 
       adj_inc_S2  = adj_inc_S2)
}

# Age-adjusted prevalence and incidence of S2 under SoC
adj_SoC <- age_adjusted_prev_inc(m_H = m_H_SoC, 
                                 m_S1 = m_S1_SoC,
                                 m_S2 = m_S2_SoC,
                                 m_new_S2 = res_SoC$m_new_S2,
                                 m_at_risk = res_SoC$m_at_risk,
                                 std2000 = std2000)

# Age-adjusted prevalence and incidence of S2 under treatment
adj_Trt <- age_adjusted_prev_inc(m_H = m_H_Trt,
                                 m_S1 = m_S1_Trt,
                                 m_S2 = m_S2_Trt,
                                 m_new_S2 = res_Trt$m_new_S2,
                                 m_at_risk = res_Trt$m_at_risk,
                                 std2000 = std2000)

## Survival
# Function to compute birth cohort-specific survival and life expectancy
cohort_survival <- function(year_start_index,
                            a_M = res_SoC$a_M,
                            age_start_index = 1,
                            alive_states = c("H", "S1", "S2"),
                            cycle_length = 1) {
  
  # Maximum follow-up before running out of modeled ages or years
  t_max <- min(n_ages  - age_start_index,
               n_years - year_start_index)
  idx <- 0:t_max
  
  # Extract the birth cohort diagonal of the population trace array
  alive <- sapply(idx, function(t) {
    sum(a_M[age_start_index + t, alive_states, year_start_index + t])
  })
  
  # Obtain vector of birth cohort-specific survival at each age/cycle
  v_cohort_surv <- alive / alive[1]
  
  # Compute birth cohort-specific life expectancy
  le <- sum(v_cohort_surv) * cycle_length
  
  # Return results in a list
  return(list(
    survival = cohort_surv,
    life_expectancy = le,
    cycles = idx,
    ages = as.numeric(gsub("_yo", "", dimnames(a_M)[[1]][age_start_index + idx])),
    years = as.numeric(dimnames(a_M)[[3]][year_start_index + idx])
  ))
}

# Specify birth cohort year(s) (here, we specify all possible years)
cohort_indices <- 1:(n_years - 1)

# Obtain birth cohort-specific survival under SoC
cohort_surv_list_SoC <- lapply(cohort_indices, cohort_survival)
names(cohort_surv_list_SoC) <- v_names_years[cohort_indices]
cohort_surv_list_SoC

# Obtain birth cohort-specific survival under treatment
cohort_surv_list_Trt <- lapply(cohort_indices, period_survival, a_M = res_Trt$a_M)
names(period_surv_list_Trt) <- v_names_years[cohort_indices]
cohort_surv_list_Trt

# Function to compute period-specific survival for all calendar years
period_survival <- function(year_index,
                            a_P = a_P_SoC,
                            age_start_index = 1,
                            init_state = c(H = 1, S1 = 0, S2 = 0, D = 0),
                            alive_states = c("H", "S1", "S2"),
                            cycle_length = 1) {
  
  # Maximum follow-up before running out of modeled ages
  t_max <- n_ages - age_start_index
  idx <- 0:t_max
  
  # Initialize period life table
  m_life_table <- matrix(0,
                         nrow = length(idx),
                         ncol = n_states,
                         dimnames = list(paste0("t", idx), v_names_states))
  
  # Input period life table at starting age
  m_life_table[1, names(init_state)] <- init_state
  
  # Apply fixed calendar-year transition probabilities across ages
  for (t in 1:t_max) {
    age_index <- age_start_index + t - 1
    m_life_table[t + 1, ] <- m_life_table[t, ] %*% a_P[, , age_index, year_index]
  }
  
  # Number alive at each age in the period life table
  alive <- rowSums(m_life_table[, alive_states, drop = FALSE])
  
  # Obtain vector of period-specific survival
  per_surv <- alive / alive[1]
  
  # Compute period-specific life expectancy
  le <- sum(per_surv) * cycle_length
  
  # Return results in a list
  return(list(survival = per_surv,
              life_expectancy = le,
              life_table_trace = m_life_table,
              cycles = idx,
              ages = as.numeric(gsub("_yo", "", v_names_ages[age_start_index + idx])),
              year = as.numeric(v_names_years[year_index])))
}

# Specify years
year_indices <- 1:n_years

# Obtain period-specific survival under SoC
period_surv_list_SoC <- lapply(year_indices, period_survival, a_P = a_P_SoC)
names(period_surv_list_SoC) <- v_names_years[year_indices]

# Obtain period-specific survival under treatment
period_surv_list_Trt <- lapply(year_indices, period_survival, a_P = a_P_Trt)
names(period_surv_list_Trt) <- v_names_years[year_indices]


#******************************************************************************
# 08 Visualization ------------------------------------------------------------
#******************************************************************************
## Crude prevalence of S2
# Create data frame for plotting
df_prev <- data.frame(Year = as.numeric(v_names_years),
                      SoC  = crude_prev_S2_SoC,
                      Trt = crude_prev_S2_Trt)

# Plot crude prevalence of S2 under SoC and treatment
ggplot(df_prev, aes(x = Year)) +
  geom_line(aes(y = SoC, colour = "Standard of Care"), linewidth = 1.2) +
  geom_line(aes(y = Trt, colour = "Treatment"), linewidth = 1.2) +
  labs(title = "Crude Prevalence of Sicker (S2) Status",
       x = "Calendar Year",
       y = "Crude Prevalence",
       colour = "") +
  scale_x_continuous(breaks = seq(2023, 2100, by = 10)) +
  theme_classic() +
  theme(legend.position = "bottom")

## Crude incidence of S2
# Create data frame for plotting
df_inc <- data.frame(Year = as.numeric(v_names_years),
                     SoC  = res_SoC$crude_inc_S2,
                     Trt = res_Trt$crude_inc_S2)

# Plot crude incidence of S2 under SoC and treatment
ggplot(df_inc, aes(x = Year)) +
  geom_line(aes(y = SoC, colour = "Standard of Care"), linewidth = 1.2) +
  geom_line(aes(y = Trt, colour = "Treatment"), linewidth = 1.2) +
  labs(title = "Crude Incidence of Sicker (S2) Status",
       x = "Year",
       y = "Crude Incidence",
       colour = "") +
  theme_classic() +
  theme(legend.position = "bottom")

## Age-specific prevalence of S2
# Create data frame for SoC for plotting
df_age_prev_SoC <- as.data.frame(m_age_prev_S2_SoC) %>%
  mutate(Age = as.numeric(gsub("_yo", "", rownames(.)))) %>%
  pivot_longer(cols = -Age,
               names_to = "Year",
               values_to = "Prevalence") %>%
  mutate(Year = as.numeric(Year),
         Strategy = "Standard of Care")

# Create data frame for treatment for plotting
df_age_prev_Trt <- as.data.frame(m_age_prev_S2_Trt) %>%
  mutate(Age = as.numeric(gsub("_yo", "", rownames(.)))) %>%
  pivot_longer(cols = -Age,
               names_to = "Year",
               values_to = "Prevalence") %>%
  mutate(Year = as.numeric(Year),
         Strategy = "Treatment")

# Combine data frames for SoC and treatment
df_age_prev <- bind_rows(df_age_prev_SoC, df_age_prev_Trt)

# Plot age-specific prevalence of S2 by year, faceting by strategy (SoC and treatment)
ggplot(df_age_prev, aes(x = Age, y = Prevalence, group = Year, colour = Year)) +
  geom_line(alpha = 0.65, linewidth = 0.7) +
  facet_wrap(~ Strategy) +
  scale_colour_viridis_c() +
  labs(title = "Age-Specific Prevalence of Sicker Status (S2) by Calendar Year",
       x = "Age",
       y = "Prevalence of S2",
       colour = "Calendar Year") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Create data frame for select years
df_age_prev_selected <- df_age_prev %>%
  filter(Year %in% c(2023, 2050, 2075, 2100))

# Plot age-specific prevalence of S2 by strategy, faceting by selected years
ggplot(df_age_prev_selected,
       aes(x = Age, 
           y = Prevalence,
           colour = Strategy)) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ Year) +
  labs(title = "Age-Specific Prevalence of Sicker Status (S2) in Selected Calendar Years",
       x = "Age",
       y = "Prevalence of S2",
       colour = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

## Age-specific incidence of S2
# Create data frame for SoC for plotting
df_age_inc_SoC <- as.data.frame(m_age_inc_S2_SoC) %>%
  mutate(Age = as.numeric(gsub("_yo", "", rownames(.)))) %>%
  pivot_longer(cols = -Age,
               names_to = "Year",
               values_to = "Incidence") %>%
  mutate(Year = as.numeric(Year),
         Strategy = "Standard of Care")

# Create data frame for treatment for plotting
df_age_inc_Trt <- as.data.frame(m_age_inc_S2_Trt) %>%
  mutate(Age = as.numeric(gsub("_yo", "", rownames(.)))) %>%
  pivot_longer(cols = -Age,
               names_to = "Year",
               values_to = "Incidence") %>%
  mutate(Year = as.numeric(Year),
         Strategy = "Treatment")

# Combine data frames for SoC and treatment
df_age_inc <- bind_rows(df_age_inc_SoC, df_age_inc_Trt)

# Remove 2023 from data frame
df_age_inc_plot <- df_age_inc %>%
  filter(Year >= 2024)

# Plot age-specific incidence by year, faceting by strategy
ggplot(df_age_inc_plot,
       aes(x = Age, 
           y = Incidence, 
           group = Year, 
           colour = Year)) +
  geom_line(alpha = 0.65, linewidth = 0.7) +
  facet_wrap(~ Strategy) +
  scale_colour_viridis_c() +
  labs(title = "Age-Specific Incidence of Sicker Status (S2) by Calendar Year",
       x = "Age",
       y = "Incidence of S2",
       colour = "Calendar Year") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Create data frame for select years
df_age_inc_selected <- df_age_inc %>%
  filter(Year %in% c(2024, 2050, 2075, 2100))

# Plot age-specific incidence by strategy, faceting by selected years
ggplot(df_age_inc_selected,
       aes(x = Age, y = Incidence,
           colour = Strategy)) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ Year) +
  labs(title = "Age-Specific Incidence of Sicker Status (S2) in Selected Calendar Years",
       x = "Age",
       y = "Incidence of S2",
       colour = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

## Age-adjusted prevalence and incidence of S2
# Create a combined data frame for age-adjusted prevalence and incidence under SoC and treatment
df_adj <- bind_rows(data.frame(Year = as.numeric(v_names_years),
                               Strategy = "Standard of Care",
                               adj_prev_S2 = adj_SoC$adj_prev_S2,
                               adj_inc_S2 = adj_SoC$adj_inc_S2),
                    data.frame(Year = as.numeric(v_names_years),
                               Strategy = "Treatment",
                               adj_prev_S2   = adj_Trt$adj_prev_S2,
                               adj_inc_S2    = adj_Trt$adj_inc_S2))

# Plot age-adjusted prevalence of S2 by strategy
ggplot(df_adj, aes(x = Year, 
                   y = adj_prev_S2,
                   colour = Strategy)) +
  geom_line(linewidth = 1.1) +
  labs(title = "Age-Adjusted Prevalence of S2",
       x = "Calendar Year",
       y = "Age-Adjusted Prevalence",
       colour = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Plot age-adjusted incidence of S2 by strategy
ggplot(df_adj, aes(x = Year, 
                   y = adj_inc_S2,
                   colour = Strategy)) +
  geom_line(linewidth = 1.1) +
  labs(title = "Age-Adjusted Incidence of S2",
       x = "Calendar Year",
       y = "Age-Adjusted Incidence",
       colour = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

## Additional plots
years <- as.numeric(v_names_years)

# Total number of individuals by health state and year under SoC
v_tot_H_year_SoC   <- colSums(m_H_SoC) # Healthy
v_tot_S1_year_SoC  <- colSums(m_S1_SoC) # Sick
v_tot_S2_year_SoC  <- colSums(m_S2_SoC) # Sicker
v_tot_D_year_SoC   <- colSums(m_D_SoC) # Dead
v_tot_Pop_year_SoC <- colSums(m_Pop_SoC) # Total population alive

# Total number of individuals by health state and year under treatment
v_tot_H_year_Trt   <- colSums(m_H_Trt) # Healthy
v_tot_S1_year_Trt  <- colSums(m_S1_Trt) # Sick
v_tot_S2_year_Trt  <- colSums(m_S2_Trt) # Sicker
v_tot_D_year_Trt   <- colSums(m_D_Trt) # Dead
v_tot_Pop_year_Trt <- colSums(m_Pop_Trt) # Total population alive

# Plot total population alive under SoC vs treatment across calendar years
df_tot_pop <- data.frame(Year = rep(years, 2),
                         Strategy = rep(c("Standard of Care", "Treatment"), 
                                        each = length(years)),
                         Population = c(v_tot_Pop_year_SoC, v_tot_Pop_year_Trt))
ggplot(df_tot_pop,
       aes(x = Year, 
           y = Population,
           colour = Strategy)) +
  geom_line(linewidth = 1.1) +
  scale_y_continuous(labels = comma) +
  labs(title = "Total Population Alive Under Standard of Care vs. Treatment",
       subtitle = "Population State-Transition Model (pSTM) Matrix Formulation",
       x = "Calendar Year",
       y = "Total Population Alive",
       colour = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Plot crude prevalence of H, S1, and S2 under SoC across calendar years
df_prev_SoC <- data.frame(Year = years,
                          Healthy = 100 * v_tot_H_year_SoC / v_tot_Pop_year_SoC,
                          Sick = 100 * v_tot_S1_year_SoC / v_tot_Pop_year_SoC,
                          Sicker = 100 * v_tot_S2_year_SoC / v_tot_Pop_year_SoC) %>%
  pivot_longer(cols = c(Healthy, Sick, Sicker),
               names_to = "Health_State",
               values_to = "Prevalence")
ggplot(df_prev_SoC,
       aes(x = Year, 
           y = Prevalence,
           colour = Health_State)) +
  geom_line(linewidth = 1.1) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "Healthy, Sick, and Sicker Prevalence under Standard of Care",
       subtitle = "Population State-Transition Model (pSTM) Matrix Formulation",
       x = "Calendar Year",
       y = "Prevalence (%)",
       colour = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Plot crude prevalence of H, S1, and S2 under treatment across calendar years
df_prev_Trt <- data.frame(Year = years,
                          Healthy = 100 * v_tot_H_year_Trt / v_tot_Pop_year_Trt,
                          Sick = 100 * v_tot_S1_year_Trt / v_tot_Pop_year_Trt,
                          Sicker = 100 * v_tot_S2_year_Trt / v_tot_Pop_year_Trt) %>%
  pivot_longer(cols = c(Healthy, Sick, Sicker),
               names_to = "Health_State",
               values_to = "Prevalence")
ggplot(df_prev_Trt,
       aes(x = Year, 
           y = Prevalence,
           colour = Health_State)) +
  geom_line(linewidth = 1.1) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "Healthy, Sick, and Sicker Prevalence under Treatment",
       subtitle = "Population State-Transition Model (pSTM) Matrix Formulation",
       x = "Calendar Year",
       y = "Prevalence (%)",
       colour = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Combined prevalence plot, with strategy panels
df_prev_combined <- bind_rows(df_prev_SoC %>% mutate(Strategy = "Standard of Care"),
                              df_prev_Trt %>% mutate(Strategy = "Treatment"))
ggplot(df_prev_combined,
       aes(x = Year, 
           y = Prevalence,
           colour = Health_State)) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ Strategy) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "Healthy, Sick, and Sicker Prevalence by Strategy",
       subtitle = "Population State-Transition Model (pSTM) Matrix Formulation",
       x = "Calendar Year",
       y = "Prevalence (%)",
       colour = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Age-period-cohort (APC) hexamap of S2 prevalence
source("hexagon_apc_functions.R") 
create_hex_apc_plot(m_age_prev_S2_SoC,
                    first_age = 0,
                    first_period = n_year_min,
                    interval = 1,
                    isoline_interval = 5,
                    title_text = "Prevalence of Sicker (S2) State",
                    scale_units = "Proportions",
                    label_size = 0.4,
                    zoom_factor = 1)

################################################################################
######  Population State-Transition Models (pSTMs): The Sick-Sicker Model  #####
######  A Matrix Implementation  ###############################################
################################################################################

#* This code accompanies the manuscript 'A Tutorial on Population State-Transition
#* Models and their Implementation in R'. We build a Sick-Sicker pSTM that compares
#* key epidemiological outcomes between a hypothetical Standard of Care (SoC) and
#* treatment, incorporating population counts, births, and mortality rate data 
#* from the US Census Bureau for 2023-2100. 

# Authors:
#* - Jane Fan, MPH (1)
#* - Fernando Alarid-Escudero, PhD (2) 

# Affiliations: 	
#* 1 Department of Epidemiology and Population Health, Stanford University School
#*   of Medicine, Stanford, California, USA
#* 2 Department of Health Policy, School of Medicine, and Stanford Health Policy, 
#*   and Freeman-Spogli Institute for International Studies, Stanford University, 
#*   Stanford, California, USA

#* Please cite the manuscript when using this code
#* This tutorial used:
#* R version 4.3.2 (2023-10-31)
#* Platform: x86_64-apple-darwin20 (64-bit)
#* Running under: macOS 15.4.1
#* RStudio: Version 2023.12.0+369 (2023.12.0+369)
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
pop <- read.csv("pop.csv")
births <- read.csv("births.csv")
mort_rate <- read.csv("mort rate.csv")

# Format population count data
pop_final <- pop %>%
  filter(SEX == 0, ORIGIN == 0, RACE == 0) %>%
  group_by(YEAR) %>%
  summarise(across(POP_0:POP_100, ~ sum(.x, na.rm = TRUE)), 
            .groups = "drop") %>%
  select(YEAR, POP_0:POP_100) %>%
  rename(year = YEAR) %>%
  pivot_longer(cols = starts_with("POP_"), names_to = "age", 
               values_to = "population") %>%
  mutate(age = as.integer(str_remove(age, "POP_"))) %>%
  subset(year > 2022)

# Format birth data
births_final <- births %>% 
  filter(RACE_HISP == 0, SEX == 0) %>%
  group_by(YEAR) %>%
  summarise(BIRTHS = sum(BIRTHS, na.rm = TRUE), .groups = "drop") %>%
  select(YEAR, BIRTHS) %>%
  rename(year = YEAR, births = BIRTHS)

# Format mortality rate data
mort_final <- mort_rate %>%
  filter(NATIVITY == 0, SEX == 0, GROUP == 0) %>%
  group_by(YEAR) %>%
  summarise(across(ASDR_0:ASDR_100, ~ sum(.x, na.rm = TRUE)), 
            .groups = "drop") %>%
  select(YEAR, ASDR_0:ASDR_100) %>%
  rename(year = YEAR) %>%
  pivot_longer(cols = starts_with("ASDR_"), names_to = "age", 
               values_to = "mort_rate") %>%
  mutate(age = as.integer(str_remove(age, "ASDR_")))

#******************************************************************************
# 03 Input model parameters ---------------------------------------------------
#******************************************************************************
## General setup --------------------------------------------------------------
n_age_min     <- 0                       # Min age
n_age_max     <- 100                     # Max age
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
# Rate of becoming Sick when Healthy varies with age and year according to a
# Gompertz distribution
# Gompertz parameters
alpha <- 0.001                          # hazard at age 0 (birth)
beta_age <- log(0.15 / alpha) / 100     # age effect

# Calendar-year effect (1% increase per year)
beta_ct <- log(1.01)
base_year <- 2023
ages  <- n_age_min:n_age_max
years <- n_year_min:n_year_max

m_r_HS1 <- alpha * outer(
    exp(beta_age * ages),
    exp(beta_ct * (years - base_year))
)
# plot m_r_HS1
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
m_r_death_S1 <- m_r_death_H * hr_S1 # Age-specific mortality rate in S1
m_r_death_S2 <- m_r_death_H * hr_S2 # Age-specific mortality rate in S2

#******************************************************************************
# 04 Population Distribution --------------------------------------------------
#******************************************************************************
# Hypothetical age distribution of Healthy individuals in 2023
v_p_H_ages_2023_burn_in <- seq(1, 0.20, length.out = (n_ages))
# Hypothetical age distribution of Sick individuals in 2023
v_p_S1_ages_2023_burn_in <- 0.8*(1 - seq(1, 0.20, length.out = (n_ages)))
# Hypothetical age distribution of Sicker individuals in 2023
v_p_S2_ages_2023_burn_in <- 0.2*(1 - seq(1, 0.20, length.out = (n_ages)))

# Make sure all rows sum to 1
rowSums(cbind(v_p_H_ages_2023_burn_in,
              v_p_S1_ages_2023_burn_in,
              v_p_S2_ages_2023_burn_in))

# Dataframe for hypothetical age distribution of population by disease status
df_status_2023 <- data.frame(Age = 0:(n_ages - 1),
                             Healthy = v_p_H_ages_2023_burn_in,
                             Sick = v_p_S1_ages_2023_burn_in,
                             Sicker = v_p_S2_ages_2023_burn_in) %>%
    pivot_longer(cols = c(Healthy, Sick, Sicker), names_to = "Disease_Status",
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

# Burn-in
### Initial state matrix ----
#* Age-specific health state distribution in the first year 
m_init_burn_in <- cbind(H = v_pop_age_2023*v_p_H_ages_2023_burn_in, 
                        S1 = v_pop_age_2023*v_p_S1_ages_2023_burn_in, 
                        S2 = v_pop_age_2023*v_p_S2_ages_2023_burn_in, 
                        D = 0)
## Initialize transition probability array for SoC ----
a_P_SoC_burn_in <- array(0,
                 dim = c(n_states, n_states, n_ages, n_years),
                 dimnames = list(v_names_states, v_names_states, v_names_ages,
                                 v_names_years))
# From H
m_tot_rate_H <- m_r_HS1 + m_r_death_H   # total rate of exiting H
a_P_SoC_burn_in["H","H",,]  <- exp(-m_tot_rate_H)
a_P_SoC_burn_in["H","S1",,] <- (m_r_HS1 / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
a_P_SoC_burn_in["H","D",,]  <- (m_r_death_H / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))

# From S1
r_S1S2_SoC <- r_S1S2
m_tot_rate_S1 <- r_S1H + r_S1S2_SoC + m_r_death_S1 # total rate of exiting S1
a_P_SoC_burn_in["S1","H",,] <- (r_S1H / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
a_P_SoC_burn_in["S1","S1",,] <- exp(-m_tot_rate_S1)
a_P_SoC_burn_in["S1","S2",,] <- (r_S1S2_SoC / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
a_P_SoC_burn_in["S1","D",,] <- (m_r_death_S1 / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))

# From S2
a_P_SoC_burn_in["S2","S2",,] <- exp(-m_r_death_S2)
a_P_SoC_burn_in["S2","D",,]  <- 1 - exp(-m_r_death_S2)

# From D (absorbing state)
a_P_SoC_burn_in["D","D",,] <- 1

## Model for SoC ----
# Initialize population array
a_M_SoC_burn_in <- array(0,
                 dim = c(n_ages, n_states, n_years),
                 dimnames = list(v_names_ages, v_names_states, v_names_years))

# Store initial state matrix in the first row of the population trace array
a_M_SoC_burn_in[, , 1] <- m_init_burn_in

# Initialize matrix for number of incident cases of S2
m_new_S2_SoC_burn_in <- matrix(0,
                       nrow = n_ages,
                       ncol = n_years,
                       dimnames = list(v_names_ages, v_names_years))

# Initialize matrix for number of individuals at risk for S2
m_at_risk_SoC_burn_in <- matrix(0,
                        nrow = n_ages,
                        ncol = n_years,
                        dimnames = list(v_names_ages, v_names_years))

# Simulation loop, for years 2 to n_years (year+1)
for (year in 1:(n_years - 1)) {
    
    # Update influx into population at 1st age (age 0)
    # Newborns enter Healthy
    a_M_SoC_burn_in[1, "H", year + 1] <- v_newborns[year + 1]
    a_M_SoC_burn_in[1, "S1", year + 1] <- 0
    a_M_SoC_burn_in[1, "S2", year + 1] <- 0
    a_M_SoC_burn_in[1, "D", year + 1] <- 0
    
    # # Simulation loop, for ages 1 to n_ages
    for (a in 1:(n_ages - 1)) {
        
        # Population trace
      a_M_SoC_burn_in[a + 1, , year + 1] <- a_M_SoC_burn_in[a, , year] %*% a_P_SoC_burn_in[, , a, year]
        
        # Incident S2 cases
        m_new_S2_SoC_burn_in[a, year + 1] <- a_M_SoC_burn_in[a, "S1", year] *
            a_P_SoC_burn_in["S1", "S2", a, year]
        
        # Population at risk
        m_at_risk_SoC_burn_in[a, year + 1] <- a_M_SoC_burn_in[a, "H", year] + 
          a_M_SoC_burn_in[a, "S1", year]
    }
}

# State occupancy matrices under SoC by age and year
m_H_SoC_burn_in  <- a_M_SoC_burn_in[, "H", ] # Healthy state
m_S1_SoC_burn_in <- a_M_SoC_burn_in[, "S1", ] # Sick state S1
m_S2_SoC_burn_in <- a_M_SoC_burn_in[, "S2", ] # Sicker state S2
m_D_SoC_burn_in  <- a_M_SoC_burn_in[, "D", ] # Dead state

# Matrix of the total population alive under SoC by age and year
m_Pop_SoC_burn_in <- m_H_SoC_burn_in + m_S1_SoC_burn_in + m_S2_SoC_burn_in

## Crude prevalence
# Under SoC
crude_prev_H_SoC <- colSums(m_H_SoC_burn_in) / colSums(m_Pop_SoC_burn_in)
crude_prev_S1_SoC <- colSums(m_S1_SoC_burn_in) / colSums(m_Pop_SoC_burn_in)
crude_prev_S2_SoC <- colSums(m_S2_SoC_burn_in) / colSums(m_Pop_SoC_burn_in)

# Crude incidence under SoC
crude_inc_S2_SoC <- ifelse(colSums(m_at_risk_SoC_burn_in) > 0,
                           colSums(m_new_S2_SoC_burn_in) / colSums(m_at_risk_SoC_burn_in),
                           NA)

# which.max(crude_prev_H_SoC)
which.min(crude_prev_S1_SoC)
which.min(crude_prev_S2_SoC)
which.min(crude_inc_S2_SoC)

lowest_yr <- 2070

# 1. Run the model until crude prevalence for SoC is the lowest
# 2. Obtain prevalences for H, S1, and S2 at the year at which crude incidence is the lowest
v_H_SoC_burn_in  <- a_M_SoC_burn_in[, "H", as.character(lowest_yr)] # Healthy state
v_S1_SoC_burn_in <- a_M_SoC_burn_in[, "S1", as.character(lowest_yr)] # Sick state S1
v_S2_SoC_burn_in <- a_M_SoC_burn_in[, "S2", as.character(lowest_yr)] # Sicker state S2
v_D_SoC_burn_in  <- a_M_SoC_burn_in[, "D", as.character(lowest_yr)] # Dead state
v_Pop_SoC_burn_in <- m_Pop_SoC_burn_in[, as.character(lowest_yr)]
v_p_H_ages <- as.numeric(v_H_SoC_burn_in / v_Pop_SoC_burn_in)
v_p_S1_ages <- as.numeric(v_S1_SoC_burn_in / v_Pop_SoC_burn_in)
v_p_S2_ages <- as.numeric(v_S2_SoC_burn_in / v_Pop_SoC_burn_in)

#******************************************************************************
# 05 Population Matrices -----------------------------------------------------
#******************************************************************************
### Initial state matrix ----
#* Age-specific health state distribution in the first year 
m_init <- cbind(H = v_pop_age_2023*v_p_H_ages, 
                S1 = v_pop_age_2023*v_p_S1_ages, 
                S2 = v_pop_age_2023*v_p_S2_ages, 
                D = 0)

## Initialize transition probability array for SoC ----
a_P_SoC <- array(0,
                 dim = c(n_states, n_states, n_ages, n_years),
                 dimnames = list(v_names_states, v_names_states, v_names_ages,
                                 v_names_years))
# From H
m_tot_rate_H <- m_r_HS1 + m_r_death_H   # total rate of exiting H
a_P_SoC["H","H",,]  <- exp(-m_tot_rate_H)
a_P_SoC["H","S1",,] <- (m_r_HS1 / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
a_P_SoC["H","D",,]  <- (m_r_death_H / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))

# From S1
r_S1S2_SoC <- r_S1S2
m_tot_rate_S1 <- r_S1H + r_S1S2_SoC + m_r_death_S1 # total rate of exiting S1
a_P_SoC["S1","H",,] <- (r_S1H / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
a_P_SoC["S1","S1",,] <- exp(-m_tot_rate_S1)
a_P_SoC["S1","S2",,] <- (r_S1S2_SoC / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
a_P_SoC["S1","D",,] <- (m_r_death_S1 / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))

# From S2
a_P_SoC["S2","S2",,] <- exp(-m_r_death_S2)
a_P_SoC["S2","D",,]  <- 1 - exp(-m_r_death_S2)

# From D (absorbing state)
a_P_SoC["D","D",,] <- 1

## Initialize transition probability array for Treatment ----
a_P_Trt <- array(0,
                 dim = c(n_states, n_states, n_ages, n_years),
                 dimnames = list(v_names_states, v_names_states, v_names_ages,
                                 v_names_years))
# From H
m_tot_rate_H <- m_r_HS1 + m_r_death_H   # total rate of exiting H
a_P_Trt["H","H",,]  <- exp(-m_tot_rate_H)
a_P_Trt["H","S1",,] <- (m_r_HS1 / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
a_P_Trt["H","D",,]  <- (m_r_death_H / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))

# From S1
r_S1S2_Trt <- r_S1S2 * hr_S1S2_Trt
m_tot_rate_S1 <- r_S1H + r_S1S2_Trt + m_r_death_S1 # total rate of exiting S1
a_P_Trt["S1","H",,] <- (r_S1H / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
a_P_Trt["S1","S1",,] <- exp(-m_tot_rate_S1)
a_P_Trt["S1","S2",,] <- (r_S1S2_Trt / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))
a_P_Trt["S1","D",,] <- (m_r_death_S1 / m_tot_rate_S1) * (1 - exp(-m_tot_rate_S1))

# From S2
a_P_Trt["S2","S2",,] <- exp(-m_r_death_S2)
a_P_Trt["S2","D",,]  <- 1 - exp(-m_r_death_S2)

# From D (absorbing state)
a_P_Trt["D","D",,] <- 1

#******************************************************************************
# 06 Run Matrix Population STM ------------------------------------------------
#******************************************************************************
## Model for SoC ----
# Initialize population array
a_M_SoC <- array(0,
                 dim = c(n_ages, n_states, n_years),
                 dimnames = list(v_names_ages, v_names_states, v_names_years))

# Store initial state matrix in the first row of the population trace array
a_M_SoC[, , 1] <- m_init

# Initialize matrix for number of incident cases of S2
m_new_S2_SoC <- matrix(0,
                       nrow = n_ages,
                       ncol = n_years,
                       dimnames = list(v_names_ages, v_names_years))

# Initialize matrix for number of individuals at risk for S2
m_at_risk_SoC <- matrix(0,
                        nrow = n_ages,
                        ncol = n_years,
                        dimnames = list(v_names_ages, v_names_years))

# Simulation loop, for years 2 to n_years (year+1)
for (year in 1:(n_years - 1)) {
    
    # Update influx into population at 1st age (age 0)
    # Newborns enter Healthy
    a_M_SoC[1, "H", year + 1] <- v_newborns[year + 1]
    a_M_SoC[1, "S1", year + 1] <- 0
    a_M_SoC[1, "S2", year + 1] <- 0
    a_M_SoC[1, "D", year + 1] <- 0
    
    # # Simulation loop, for ages 1 to n_ages
    for (a in 1:(n_ages - 1)) {
        
        # Population trace
        a_M_SoC[a + 1, , year + 1] <- a_M_SoC[a, , year] %*% a_P_SoC[, , a, year]
        
        # Incident S2 cases
        m_new_S2_SoC[a, year + 1] <- a_M_SoC[a, "S1", year] *
            a_P_SoC["S1", "S2", a, year]
        
        # Population at risk
        m_at_risk_SoC[a, year + 1] <- a_M_SoC[a, "H", year] + 
            a_M_SoC[a, "S1", year]
    }
}

## Model for Treatment ----
# Initialize population array
a_M_Trt <- array(0,
                 dim = c(n_ages, n_states, n_years),
                 dimnames = list(v_names_ages, v_names_states, v_names_years))

# Store initial state matrix in the first row of the population trace array
a_M_Trt[, , 1] <- m_init

# Initialize matrix for number of incident cases of S2
m_new_S2_Trt <- matrix(0,
                       nrow = n_ages,
                       ncol = n_years,
                       dimnames = list(v_names_ages, v_names_years))

# Initialize matrix for number of individuals at risk for S2
m_at_risk_Trt <- matrix(0,
                        nrow = n_ages,
                        ncol = n_years,
                        dimnames = list(v_names_ages, v_names_years))

# Simulation loop (years)
for (year in 1:(n_years - 1)) {
    
    # Newborns enter Healthy
    a_M_Trt[1, "H", year + 1] <- v_newborns[year + 1]
    a_M_Trt[1, "S1", year + 1] <- 0
    a_M_Trt[1, "S2", year + 1] <- 0
    a_M_Trt[1, "D", year + 1] <- 0
    
    # Age loop
    for (a in 1:(n_ages - 1)) {
        
        # Population trace
        a_M_Trt[a + 1, , year + 1] <- a_M_Trt[a, , year] %*% a_P_Trt[, , a, year]
        
        # Incident S2 cases
        m_new_S2_Trt[a, year + 1] <- a_M_Trt[a, "S1", year] *
            a_P_Trt["S1", "S2", a, year]
        
        # Population at risk
        m_at_risk_Trt[a, year + 1] <- a_M_Trt[a, "H", year] +
            a_M_Trt[a, "S1", year]
    }
}

# State occupancy matrices under SoC by age and year
m_H_SoC  <- a_M_SoC[, "H", ] # Healthy state
m_S1_SoC <- a_M_SoC[, "S1", ] # Sick state S1
m_S2_SoC <- a_M_SoC[, "S2", ] # Sicker state S2
m_D_SoC  <- a_M_SoC[, "D", ] # Dead state

# Matrix of the total population alive under SoC by age and year
m_Pop_SoC <- m_H_SoC + m_S1_SoC + m_S2_SoC

# State occupancy matrices under treatment by age and year
m_H_Trt  <- a_M_Trt[, "H", ] # Healthy state
m_S1_Trt <- a_M_Trt[, "S1", ] # Sick state S1
m_S2_Trt <- a_M_Trt[, "S2", ] # Sicker state S2 
m_D_Trt  <- a_M_Trt[, "D", ] # Dead state

# Matrix of the total population alive under treatment by age and year
m_Pop_Trt <- m_H_Trt + m_S1_Trt + m_S2_Trt

#******************************************************************************
# 07 Outcomes -----------------------------------------------------------------
#******************************************************************************
## Crude prevalence of S2 ----
# Under SoC
crude_prev_S2_SoC <- colSums(m_S2_SoC) / colSums(m_Pop_SoC)
# Under treatment
crude_prev_S2_Trt <- colSums(m_S2_Trt) / colSums(m_Pop_Trt)

## Crude incidence of S2 ----
# Under SoC
crude_inc_S2_SoC <- ifelse(colSums(m_at_risk_SoC) > 0,
                           colSums(m_new_S2_SoC) / colSums(m_at_risk_SoC),
                           NA)
# Under treatment
crude_inc_S2_Trt <- ifelse(colSums(m_at_risk_Trt) > 0,
                           colSums(m_new_S2_Trt) / colSums(m_at_risk_Trt),
                           NA)

## Age-specific prevalence of S2 by year ----
# Under SoC
m_age_prev_S2_SoC <- m_S2_SoC/m_Pop_SoC
# Under treatment
m_age_prev_S2_Trt <- m_S2_Trt/m_Pop_Trt

## Age-specific incidence of S2 by year ----
# Under SoC
m_age_inc_S2_SoC <- ifelse(m_at_risk_SoC > 0,
                           m_new_S2_SoC / m_at_risk_SoC,
                           NA)
# Under treatment
m_age_inc_S2_Trt <- ifelse(m_at_risk_Trt > 0,
                           m_new_S2_Trt / m_at_risk_Trt,
                           NA)

## Age-adjusted prevalence and incidence of S2 ----
# Read in weights for 2000 US Standard Population
std2000 <- read.csv("std2000.csv")

# Function to compute age-adjusted prevalence and incidence
age_adjusted_prev_inc <- function(m_H, m_S1, m_S2, 
                                  m_new_S2, m_at_risk, std2000) {
  
  # Convert ages to numeric
  ages <- as.numeric(gsub("_yo", "", rownames(m_H)))
  
  # Create age groups as defined by SEER from the 2000 US Standard Population
  breaks <- c(-1, 0, 1, 4, 5, 8, 9, 11, 14, 17, 19, 24, 29, 34, 
              39, 44, 49, 54, 59, 64, 69, 74, 79, 84, Inf)
  age_group <- cut(ages,
                   breaks = breaks,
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
  m_age_inc_S2 <- ifelse(m_at_risk_g > 0,
                         m_new_S2_g / m_at_risk_g,
                         NA)
  
  # Compute age-adjusted prevalence and incidence using weights from standard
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
                                 m_new_S2 = m_new_S2_SoC,
                                 m_at_risk = m_at_risk_SoC,
                                 std2000 = std2000)
adj_prev_S2_SoC <- adj_SoC$adj_prev_S2
adj_inc_S2_SoC <- adj_SoC$adj_inc_S2

# Age-adjusted prevalence and incidence of S2 under treatment
adj_Trt <- age_adjusted_prev_inc(m_H = m_H_Trt,
                                 m_S1 = m_S1_Trt,
                                 m_S2 = m_S2_Trt,
                                 m_new_S2 = m_new_S2_Trt,
                                 m_at_risk = m_at_risk_Trt,
                                 std2000 = std2000)
adj_prev_S2_Trt <- adj_Trt$adj_prev_S2
adj_inc_S2_Trt <- adj_Trt$adj_inc_S2

## Survival ----
# Function to compute birth cohort-specific survival and life expectancy
cohort_survival <- function(year_start_index,
                            a_M,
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
  
  # Obtain vector for birth cohort-specific survival at each age/cycle
  v_cohort_surv <- alive / alive[1]
  
  # Compute birth cohort-specific life expectancy
  le <- sum(v_cohort_surv) * cycle_length # cycle length is 1
  
  # Return results in a list
  return(list(
    survival = v_cohort_surv,
    life_expectancy = le,
    cycles = idx,
    ages = as.numeric(gsub("_yo", "", dimnames(a_M)[[1]][age_start_index + idx])),
    years = as.numeric(dimnames(a_M)[[3]][year_start_index + idx])
  ))
}

# Specify birth cohort year(s) (here, we evaluate over all birth cohorts)
cohort_indices <- 1:(n_years - 1)

# Obtain birth cohort-specific survival and life expectancy under SoC
cohort_surv_list_SoC <- lapply(
    cohort_indices,
    cohort_survival,
    a_M = a_M_SoC
)
names(cohort_surv_list_SoC) <- v_names_years[cohort_indices]
cohort_surv_list_SoC 

# Obtain birth cohort-specific survival and life expectancy under treatment
cohort_surv_list_Trt <- lapply(
    cohort_indices,
    cohort_survival,
    a_M = a_M_Trt
)
names(cohort_surv_list_Trt) <- v_names_years[cohort_indices]
cohort_surv_list_Trt

# Function to compute period-specific survival and life expectancy for 
# all calendar years
period_survival <- function(year_index,
                            a_P,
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
  le <- sum(per_surv) * cycle_length # cycle length is 1
  
  # Return results in a list
  return(list(survival = per_surv,
              life_expectancy = le,
              life_table_trace = m_life_table,
              cycles = idx,
              ages = as.numeric(gsub("_yo", "", 
                                     v_names_ages[age_start_index + idx])),
              year = as.numeric(v_names_years[year_index])))
}

# Specify years
year_indices <- 1:n_years

# Obtain period-specific survival under SoC
period_surv_list_SoC <- lapply(year_indices, period_survival, a_P = a_P_SoC)
names(period_surv_list_SoC) <- v_names_years[year_indices]
period_surv_list_SoC

# Obtain period-specific survival under treatment
period_surv_list_Trt <- lapply(year_indices, period_survival, a_P = a_P_Trt)
names(period_surv_list_Trt) <- v_names_years[year_indices]
period_surv_list_Trt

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
  labs(title = "",
       x = "Calendar Year",
       y = "Crude Prevalence",
       colour = "") +
  scale_x_continuous(breaks = seq(2023, 2100, by = 10)) +
  theme_classic() +
  theme(legend.position = "bottom")

## Crude incidence of S2
# Create data frame for plotting
df_inc <- data.frame(Year = as.numeric(v_names_years),
                     SoC  = crude_inc_S2_SoC,
                     Trt = crude_inc_S2_Trt)

# Plot crude incidence of S2 under SoC and treatment
ggplot(df_inc, aes(x = Year)) +
  geom_line(aes(y = SoC, colour = "Standard of Care"), linewidth = 1.2) +
  geom_line(aes(y = Trt, colour = "Treatment"), linewidth = 1.2) +
  labs(title = "",
       x = "Year",
       y = "Crude Incidence",
       colour = "") +
  scale_x_continuous(breaks = seq(2024, 2100, by = 10)) +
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

# Plot age-specific prevalence of S2 by year, faceting by strategy 
ggplot(df_age_prev, aes(x = Age, y = Prevalence, group = Year, colour = Year)) +
  geom_line(alpha = 0.65, linewidth = 0.7) +
  facet_wrap(~ Strategy) +
  scale_colour_viridis_c() +
  labs(title = "",
       x = "Age",
       y = "Prevalence of S2",
       colour = "Calendar Year") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Create data frame for select years
df_age_prev_selected <- df_age_prev %>%
  filter(Year %in% c(2024, 2050, 2075, 2100))

# Plot age-specific prevalence of S2 by strategy, faceting by selected years
ggplot(df_age_prev_selected,
       aes(x = Age, 
           y = Prevalence,
           colour = Strategy)) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ Year) +
  labs(title = "",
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
  labs(title = "",
       x = "Age",
       y = "Incidence of S2",
       colour = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

## Age-adjusted prevalence and incidence of S2
# Create a combined data frame for age-adjusted prevalence and incidence 
# under SoC and treatment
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

# Plot crude prevalence of H, S1, and S2 under SoC across calendar years
df_prev_SoC <- data.frame(Year = years,
                          Healthy = 100 * v_tot_H_year_SoC / v_tot_Pop_year_SoC,
                          Sick = 100 * v_tot_S1_year_SoC / v_tot_Pop_year_SoC,
                          Sicker = 100 * v_tot_S2_year_SoC / 
                              v_tot_Pop_year_SoC) %>%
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
  scale_x_continuous(breaks = seq(2023, 2100, by = 10)) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Plot crude prevalence of H, S1, and S2 under treatment across calendar years
df_prev_Trt <- data.frame(Year = years,
                          Healthy = 100 * v_tot_H_year_Trt / v_tot_Pop_year_Trt,
                          Sick = 100 * v_tot_S1_year_Trt / v_tot_Pop_year_Trt,
                          Sicker = 100 * v_tot_S2_year_Trt / 
                              v_tot_Pop_year_Trt) %>%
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
  scale_x_continuous(breaks = seq(2023, 2100, by = 10)) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Combined prevalence plot, with strategy panels
df_prev_combined <- bind_rows(df_prev_SoC %>% 
                                  mutate(Strategy = "Standard of Care"),
                              df_prev_Trt %>% 
                                  mutate(Strategy = "Treatment"))
ggplot(df_prev_combined,
       aes(x = Year, 
           y = Prevalence,
           colour = Health_State)) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ Strategy) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "",
       x = "Calendar Year",
       y = "Prevalence (%)",
       colour = "") +
  scale_x_continuous(breaks = seq(2023, 2100, by = 10)) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Age-period-cohort (APC) hexamap of S2 prevalence
source("/Users/janefan/Desktop/hexagon_apc_functions.R") 
create_hex_apc_plot(m_age_prev_S2_SoC[,10:70],
                    first_age = 0,
                    first_period = n_year_min,
                    interval = 1,
                    isoline_interval = 5,
                    title_text = "Prevalence of Sicker (S2) State",
                    scale_units = "Proportions",
                    label_size = 0.4,
                    zoom_factor = 1)

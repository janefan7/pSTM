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

# Clear memory (removes all existing variables from the workspace)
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
# 02 General setup ------------------------------------------------------------
#******************************************************************************
# Define the directory where the data files are located
dir_data <- "data-raw/"

n_age_min  <- 0                   #* youngest modeled age
n_age_max  <- 100                 #* oldest modeled age class (open: "100+")
n_year_min <- 2023                #* first calendar year (c_0)
n_year_max <- 2100                #* last calendar year

v_names_ages   <- paste0(n_age_min:n_age_max, "_yo") #* age class names
v_names_years  <- as.character(n_year_min:n_year_max) #* calendar year names
v_names_states <- c("H", "S1", "S2", "D") #* health state names
v_names_alive  <- c("H", "S1", "S2") #* alive health state names

n_ages   <- length(v_names_ages)     #* number of age classes  (n_A = 101)
n_years  <- length(v_names_years)    #* number of calendar years (78)
n_cycles <- n_years - 1              #* number of transitions   (n_T = 77)
n_states <- length(v_names_states)   #* number of health states (n_S = 4)
n_t_cycle_length <- 1                #* cycle length, in years (Delta t)

v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0) # new births are born into H

#******************************************************************************
# 03 Load and format data -----------------------------------------------------
#******************************************************************************

# Population, birth, and mortality rate projections from the US Census Bureau
df_pop       <- read.csv(paste0(dir_data, "pop.csv"))
df_births    <- read.csv(paste0(dir_data, "births.csv"))
df_mort_rate <- read.csv(paste0(dir_data, "mort rate.csv"))

# 2000 U.S. Standard Population weights by age group (for age-adjusted rates)
df_std2000   <- read.csv(paste0(dir_data, "std2000.csv"))

# Census population counts by age and year (total sex / origin / race)
v_sel_pop <- with(df_pop, SEX == 0 & ORIGIN == 0 & RACE == 0 & YEAR >= n_year_min)
m_pop_census <- t(as.matrix(df_pop[v_sel_pop, paste0("POP_", n_age_min:n_age_max)]))
dimnames(m_pop_census) <- list(v_names_ages, v_names_years)

# Census births by year (total race and Hispanic origin / sex)
v_sel_births <- with(df_births, RACE_HISP == 0 & SEX == 0)
df_births_final <- df_births[v_sel_births, c("YEAR", "BIRTHS")]
v_newborns <- matrix(data = df_births_final$BIRTHS, 
                     nrow = 1, 
                     ncol = n_years, 
                     dimnames = list("newborns", v_names_years))

# Census age-specific all-cause death rates by age and year 
# (total nativity / sex / race and Hispanic origin)
v_sel_mort <- with(df_mort_rate, NATIVITY == 0 & SEX == 0 & GROUP == 0)
m_r_death_all <- t(as.matrix(df_mort_rate[v_sel_mort, 
                                          paste0("ASDR_", n_age_min:n_age_max)]))
dimnames(m_r_death_all) <- list(v_names_ages, v_names_years)

#******************************************************************************
# 04 Model parameters ---------------------------------------------------------
#******************************************************************************
# Disease onset: Gompertz in age, log-linear in calendar year
r_HS1_birth  <- 0.001            #* onset rate at age 0 (alpha)
r_HS1_age100 <- 0.15             #* onset rate at age 100
n_beta_age   <- log(r_HS1_age100 / r_HS1_birth) / (n_age_max - n_age_min)
n_beta_year  <- log(1.01)        #* 1% relative increase per calendar year

m_r_HS1 <- r_HS1_birth * outer(exp(n_beta_age  * (n_age_min:n_age_max)),
                               exp(n_beta_year * (0:(n_years - 1))))
dimnames(m_r_HS1) <- list(v_names_ages, v_names_years)

r_S1H       <- 0.500             #* recovery rate      S1 -> H
r_S1S2      <- 0.105             #* progression rate   S1 -> S2
hr_S1       <- 3                 #* HR of death in S1 vs. H
hr_S2       <- 10                #* HR of death in S2 vs. H
hr_S1S2_Trt <- 0.6               #* treatment effect on S1 -> S2

m_r_death_H  <- m_r_death_all #* mortality rate in H (background mortality)
m_r_death_S1 <- m_r_death_H * hr_S1 #* mortality rate in S1
m_r_death_S2 <- m_r_death_H * hr_S2 #* mortality rate in S2
delta_t <- n_t_cycle_length #* cycle length in years

#******************************************************************************
# 05 Run model ----------------------------------------------------------------
#******************************************************************************
# 05.1 Create transition probability arrays
## SoC
a_P_SoC <- array(0,
                 dim = c(n_states, n_states, n_ages, n_years),
                 dimnames = list(v_names_states, v_names_states, 
                                 v_names_ages, v_names_years))
### From H: competing risks between onset and death
m_r_H_tot              <- m_r_HS1 + m_r_death_H # total rate of exiting H
a_P_SoC["H", "H",  , ] <- exp(-m_r_H_tot * delta_t)
a_P_SoC["H", "S1", , ] <- (m_r_HS1     / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
a_P_SoC["H", "D",  , ] <- (m_r_death_H / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
### From S1: competing risks between recovery, progression, and death
m_r_S1_tot              <- r_S1H + r_S1S2 + m_r_death_S1 # total rate of exiting S1
a_P_SoC["S1", "H",  , ] <- (r_S1H        / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
a_P_SoC["S1", "S1", , ] <- exp(-m_r_S1_tot * delta_t)
a_P_SoC["S1", "S2", , ] <- (r_S1S2   / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
a_P_SoC["S1", "D",  , ] <- (m_r_death_S1 / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
### From S2: death is the only exit
a_P_SoC["S2", "S2", , ] <- exp(-m_r_death_S2 * delta_t)
a_P_SoC["S2", "D",  , ] <- 1 - exp(-m_r_death_S2 * delta_t)
### From D: absorbing
a_P_SoC["D", "D", , ] <- 1
m_r_S1_tot_SoC <- m_r_S1_tot # keep SoC total exit rate from S1 for person-time

## Treatment
a_P_Trt <- array(0,
                 dim = c(n_states, n_states, n_ages, n_years),
                 dimnames = list(v_names_states, v_names_states, 
                                 v_names_ages, v_names_years))
### From H: competing risks between onset and death
m_r_H_tot <- m_r_HS1 + m_r_death_H # total rate of exiting H
a_P_Trt["H", "H",  , ] <- exp(-m_r_H_tot * delta_t)
a_P_Trt["H", "S1", , ] <- (m_r_HS1     / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
a_P_Trt["H", "D",  , ] <- (m_r_death_H / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
### From S1: competing risks between recovery, progression, and death
r_S1S2_Trt  <- r_S1S2 * hr_S1S2_Trt # progression rate S1 -> S2 under treatment
m_r_S1_tot  <- r_S1H + r_S1S2_Trt + m_r_death_S1 # total rate of exiting S1
a_P_Trt["S1", "H",  , ] <- (r_S1H        / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
a_P_Trt["S1", "S1", , ] <- exp(-m_r_S1_tot * delta_t)
a_P_Trt["S1", "S2", , ] <- (r_S1S2_Trt   / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
a_P_Trt["S1", "D",  , ] <- (m_r_death_S1 / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
### From S2: death is the only exit
a_P_Trt["S2", "S2", , ] <- exp(-m_r_death_S2 * delta_t)
a_P_Trt["S2", "D",  , ] <- 1 - exp(-m_r_death_S2 * delta_t)
### From D: absorbing
a_P_Trt["D", "D", , ] <- 1
m_r_S1_tot_Trt <- m_r_S1_tot # keep Trt total exit rate from S1 for person-time

# Load post-processing functions
source("R/functions.R")

# 05.2 Burn-in
# Load `f_burn_in` function from R/functions.R file to obtain initial population 
# after burn-in period
m_init <- f_burn_in(a_P = a_P_SoC, v_pop_target = m_pop_census[, 1],
                    v_newborns_burn_in = v_newborns[1], n_burn = 200)

# 05.3 Run pSTM for SoC and Trt
## Initialize population trace arrays [age, state, year]
a_M_SoC <- array(0, 
                 dim = c(n_ages, n_states, n_years),
                 dimnames = list(v_names_ages, v_names_states, v_names_years))
a_M_Trt <- array(0, 
                 dim = c(n_ages, n_states, n_years),
                 dimnames = list(v_names_ages, v_names_states, v_names_years))

## Store initial state matrix for the first calendar year of the population trace 
## array using the population after burn-in period
a_M_SoC[, , 1] <- m_init
a_M_Trt[, , 1] <- m_init

## Period life table initialized with starting value
l_init <- 1 

## Initialize transition dynamics array 
## a_TR[age, from, to, t] = number of individuals aged `age` in year t who make
## the transition from -> to during cycle t. AGE AND YEAR ARE BOTH INDEXED AT
## THE START OF THE CYCLE, matching the definition of N^inc(a, c_t) in the text.
a_TR_SoC <- array(0, dim = c(n_ages, n_states, n_states, n_cycles),
                  dimnames = list(v_names_ages, v_names_states,
                                  v_names_states, v_names_years[1:n_cycles]))
a_TR_Trt <- array(0, dim = c(n_ages, n_states, n_states, n_cycles),
                  dimnames = list(v_names_ages, v_names_states,
                                  v_names_states, v_names_years[1:n_cycles]))

n_P_years <- dim(a_P_SoC)[4]  # 1 => time-invariant rates
### Simulation loop over calendar-year cycles
for (year in 1:n_cycles) { # year <- 1
  
  # Index for transition probability array (may be time-varying)
  t_P <- if (n_P_years == 1) 1 else year 
  
  # Newborns enter the youngest age class in the birth state, Healthy in this example
  a_M_SoC[1, , year + 1]  <- v_newborns[year + 1] * v_birth_state
  a_M_Trt[1, , year + 1]  <- v_newborns[year + 1] * v_birth_state
  
  # Simulation loop, for ages 1 to n_ages
  for (a in 1:(n_ages)) { # a <- 1
    # State vector of age class a at the start of the cycle
    v_from_SoC <- a_M_SoC[a, , year]
    v_from_Trt <- a_M_Trt[a, , year]
    
    # Destination state vector: m(a, c_t) %*% P(a, c_t), the manuscript's
    # aging equation written literally.
    v_dest_SoC <- as.vector(v_from_SoC %*% a_P_SoC[, , a, t_P])
    v_dest_Trt <- as.vector(v_from_Trt %*% a_P_Trt[, , a, t_P])
    
    # Transition counts: element [r, s] is the number of individuals who move
    # from state r to state s. Multiplying the matrix by v_from scales row r
    # by m_r(a, c_t) (element-wise multiplication), because R recycles down the 
    # columns. Note that colSums() of this matrix equals v_dest.
    a_TR_SoC[a, , , year] <- v_from_SoC * a_P_SoC[, , a, t_P]
    a_TR_Trt[a, , , year] <- v_from_Trt * a_P_Trt[, , a, t_P]
    
    # Survivors age one year. Individuals in the oldest class stay in it if
    # it is open-ended (e.g., "n_A - 1 and over"); otherwise, they leave the model.
    if (a < n_ages) {
      a_M_SoC[a + 1, , year + 1]  <- a_M_SoC[a + 1, , year + 1] + v_dest_SoC
      a_M_Trt[a + 1, , year + 1]  <- a_M_Trt[a + 1, , year + 1] + v_dest_Trt
    } else {
      a_M_SoC[n_ages, , year + 1] <- a_M_SoC[n_ages, , year + 1] + v_dest_SoC
      a_M_Trt[n_ages, , year + 1] <- a_M_Trt[n_ages, , year + 1] + v_dest_Trt
    }
  }
}

# Store outputs in a list by strategy
l_SoC <- list(a_M = a_M_SoC,
              a_TR = a_TR_SoC)
l_Trt <- list(a_M = a_M_Trt,
              a_TR = a_TR_Trt)

# 05.4 Obtain synthetic population traces for period-specific survival and life expectancy
## Initialize synthetic population trace array
a_M_SoC_synthetic <- array(0, 
                           dim = c(n_ages, n_states, n_years),
                           dimnames = list(v_names_ages, v_names_states, v_names_years))
a_M_Trt_synthetic <- array(0, 
                           dim = c(n_ages, n_states, n_years),
                           dimnames = list(v_names_ages, v_names_states, v_names_years))

a_M_SoC_synthetic[1, ,] <- l_init*v_birth_state ## all individuals born Healthy 
a_M_Trt_synthetic[1, ,] <- l_init*v_birth_state

## Initialize synthetic transition-counts array
a_TR_SoC_synthetic <- array(0,
                            dim = c(n_ages, n_states, n_states, n_years),
                            dimnames = list(v_names_ages, v_names_states,
                                            v_names_states, v_names_years))
a_TR_Trt_synthetic <- array(0,
                            dim = c(n_ages, n_states, n_states, n_years),
                            dimnames = list(v_names_ages, v_names_states,
                                            v_names_states, v_names_years))

### Simulation loop over all years
for (year in 1:n_years) { 
  
  # Index for transition probability array (may be time-varying)
  t_P <- if (n_P_years == 1) 1 else year 
  
  # Simulation loop, for ages 1 to n_ages
  for (a in 1:(n_ages)) {
    # State vector of age class a at the start of the cycle 
    # under fixed calendar year transition rates
    v_from_SoC_synthetic <- a_M_SoC_synthetic[a, , year]
    v_from_Trt_synthetic <- a_M_Trt_synthetic[a, , year]
    
    # Destination state vector
    v_dest_SoC_synthetic <- as.vector(v_from_SoC_synthetic %*% a_P_SoC[, , a, t_P])
    v_dest_Trt_synthetic <- as.vector(v_from_Trt_synthetic %*% a_P_Trt[, , a, t_P])
    
    # Transition counts
    a_TR_SoC_synthetic[a, , , year] <- v_from_SoC_synthetic * a_P_SoC[, , a, t_P]
    a_TR_Trt_synthetic[a, , , year] <- v_from_Trt_synthetic * a_P_Trt[, , a, t_P]
    
    # Advance age while holding calendar year fixed
    if (a < n_ages) {
      a_M_SoC_synthetic[a + 1, , year] <- v_dest_SoC_synthetic 
      a_M_Trt_synthetic[a + 1, , year] <- v_dest_Trt_synthetic 
    }
  }
}

# Store outputs in a list by strategy
l_SoC$a_M_synthetic <- a_M_SoC_synthetic
l_SoC$a_TR_synthetic <- a_TR_SoC_synthetic
l_Trt$a_M_synthetic <- a_M_Trt_synthetic
l_Trt$a_TR_synthetic <- a_TR_Trt_synthetic

#******************************************************************************
# 06 Generate outcomes --------------------------------------------------------
#******************************************************************************
# 06.1 Crude and age-specific prevalence and incidence + survival + 
# restricted life expectancy outcomes
# Using 2023 transition rates 
l_out_SoC_2023 <- f_outcomes(l_SoC, n_ages, n_cycles, birth_year = 1, 
                             period_year = 1,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_SoC,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2 + m_r_death_S1,
                             n_t_cycle_length = 1,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"),
                             s_from = "S1", s_to = "S2")
l_out_Trt_2023 <- f_outcomes(l_Trt, n_ages, n_cycles, birth_year = 1, 
                             period_year = 1,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_Trt,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2_Trt + m_r_death_S1,
                             n_t_cycle_length = 1,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"),
                             s_from = "S1", s_to = "S2")

# Using 2100 transition rates
l_out_SoC_2100 <- f_outcomes(l_SoC, n_ages, n_cycles, birth_year = 1, 
                             period_year = n_years,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_SoC,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2 + m_r_death_S1,
                             n_t_cycle_length = 1,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"),
                             s_from = "S1", s_to = "S2")
l_out_Trt_2100 <- f_outcomes(l_Trt, n_ages, n_cycles, birth_year = 1, 
                             period_year = n_years,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_Trt,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2_Trt + m_r_death_S1,
                             n_t_cycle_length = 1,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"),
                             s_from = "S1", s_to = "S2")

l_out_SoC <- l_out_SoC_2023
l_out_Trt <- l_out_Trt_2023

l_out_SoC$v_prev_crude # crude prevalence
l_out_Trt$v_prev_crude
l_out_SoC$v_inc_crude # crude incidence
l_out_Trt$v_inc_crude
l_out_SoC$m_prev_age # age-specific prevalence
l_out_Trt$m_prev_age
l_out_SoC$m_inc_age # age-specific incidence
l_out_Trt$m_inc_age
l_out_SoC$v_period_surv # period-specific survival
l_out_Trt$v_period_surv
l_out_SoC$v_birth_surv # birth cohort-specific survival
l_out_Trt$v_birth_surv
l_out_SoC$restr_le_period # period-specific restricted life expectancy (2023 transition rates)
l_out_Trt$restr_le_period
l_out_SoC$restr_le_birth # birth cohort-specific restricted life expectancy (2023 rates)
l_out_Trt$restr_le_birth
l_out_SoC$v_restr_le_period_state # period-specific restricted life expectancy by state (2023 rates)
l_out_Trt$v_restr_le_period_state
l_out_SoC_2100$restr_le_period # period-specific restricted life expectancy (2100 transition rates)
l_out_Trt_2100$restr_le_period
l_out_SoC_2100$v_restr_le_period_state # period-specific restricted life expectancy by state (2100 rates)

# relative reduction in crude prevalence
v_rel_red_prev <- ((l_out_SoC$v_prev_crude - l_out_Trt$v_prev_crude) / l_out_SoC$v_prev_crude) * 100

# relative reduction in crude incidence
v_rel_red_inc <- ((l_out_SoC$v_inc_crude - l_out_Trt$v_inc_crude) / l_out_SoC$v_inc_crude) * 100

# 06.2 Standardization weights
m_G <- f_create_m_G(df_std2000)
v_w <- df_std2000$weight

# 06.3 Age-adjusted prevalence and incidence
v_prev_adj_SoC <- f_age_adjust(m_num = l_out_SoC$m_dis, 
                               m_den = l_out_SoC$m_alive, m_G, v_w)
v_prev_adj_Trt <- f_age_adjust(m_num = l_out_Trt$m_dis, 
                               m_den = l_out_Trt$m_alive, m_G, v_w)
v_inc_adj_SoC  <- f_age_adjust(m_num = l_out_SoC$m_inc_n, 
                               m_den = l_out_SoC$m_py,  m_G, v_w)
v_inc_adj_Trt  <- f_age_adjust(m_num = l_out_Trt$m_inc_n, 
                               m_den = l_out_Trt$m_py,  m_G, v_w)

# 06.4 Symmetric Kitagawa decomposition of change in crude prevalence (2100-2023)
v_w_2023 <- l_out_SoC$m_alive[,1] / sum(l_out_SoC$m_alive[,1]) # age shares in 2023
v_w_2100 <- l_out_SoC$m_alive[,n_years] / sum(l_out_SoC$m_alive[,n_years]) # age shares in 2100

v_p_2023 <- l_out_SoC$m_prev_age[,1] # age-specific prevalence in 2023
v_p_2100 <- l_out_SoC$m_prev_age[,n_years] # age-specific prevalence in 2100

m_w <- cbind(v_w_2023, v_w_2100) # age shares; columns 1 = 2023, 2 = 2100
m_p <- cbind(v_p_2023, v_p_2100) # age-specific prevalence; columns 1 = 2023, 2 = 2100

# w: age shares; p: age-specific prevalence; columns 1 = 2023, 2 = 2100
prev_part <- sum(rowMeans(m_w) * (m_p[, 2] - m_p[, 1]))
struc_part <- sum(rowMeans(m_p) * (m_w[, 2] - m_w[, 1])) # sums to the crude change

# Contributions of age-specific prevalence and age structure
tot_change <- prev_part + struc_part
prev_contribution <- (prev_part / tot_change) * 100
struc_contribution <- (struc_part / tot_change) * 100

# 06.5 Visualizations
# Plot crude prevalence of Sicker state by strategy and year
ggplot(data = data.frame(Year = as.numeric(v_names_years), 
                         Prevalence_SoC = l_out_SoC$v_prev_crude*100, 
                         Prevalence_Trt = l_out_Trt$v_prev_crude*100), 
       aes(x = Year)) + ylim(0,5) +
  geom_line(aes(y = Prevalence_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Prevalence_Trt, color = "Treatment", linetype = "Treatment")) +
  labs(x = "Year", y = "Crude prevalence (%)", color = "Strategy",
       linetype = "Strategy") +
  theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.05, 0.95),
        legend.justification = c("left", "top"),
        legend.background = element_blank(),
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot crude incidence of Sicker state by strategy and year
ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Incidence_SoC = l_out_SoC$v_inc_crude * 1000,
  Incidence_Trt = l_out_Trt$v_inc_crude * 1000), 
  aes(x = Year)) + ylim(0,5) +
  geom_line(aes(y = Incidence_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Incidence_Trt, color = "Treatment",
                linetype = "Treatment")) +
  labs(x = "Year", y = "Crude incidence (per 1,000 person-years)",
       color = "Strategy", linetype = "Strategy") +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot age-specific prevalence of Sicker state by strategy and for select years 
# (2023, 2050, 2075, 2100)
ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Prevalence_SoC = c(l_out_SoC$m_prev_age[, "2023"], l_out_SoC$m_prev_age[, "2050"],
                     l_out_SoC$m_prev_age[, "2075"], l_out_SoC$m_prev_age[, "2100"])*100,
  Prevalence_Trt = c(l_out_Trt$m_prev_age[, "2023"], l_out_Trt$m_prev_age[, "2050"],
                     l_out_Trt$m_prev_age[, "2075"], l_out_Trt$m_prev_age[, "2100"])*100,
  Year = rep(c("2023", "2050", "2075", "2100"), each = n_ages)
), aes(x = Age)) +
  geom_line(aes(y = Prevalence_SoC, color = "Standard of Care", 
                linetype = "Standard of Care")) +
  geom_line(aes(y = Prevalence_Trt, color = "Treatment", linetype = "Treatment")) +
  facet_wrap(~Year) +
  labs(x = "Age (years)", y = "Age-specific prevalence (%)", color = "Strategy",
       linetype = "Strategy") +
  scale_linetype_manual(values = c("Standard of Care" = "solid", 
                                   "Treatment" = "dashed")) +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    labels = c("0", "25", "50", "75", "100+")
  ) +
  ylim(0, 12) +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot difference in age-specific prevalence of Sicker state between strategies 
# for select years (2023, 2050, 2075, 2100)
ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Prevalence_diff = c(l_out_SoC$m_prev_age[, "2023"] - l_out_Trt$m_prev_age[, "2023"], 
                      l_out_SoC$m_prev_age[, "2050"] - l_out_Trt$m_prev_age[, "2050"],
                      l_out_SoC$m_prev_age[, "2075"] - l_out_Trt$m_prev_age[, "2075"],
                      l_out_SoC$m_prev_age[, "2100"] - l_out_Trt$m_prev_age[, "2100"])*100,
  Year = rep(c("2023", "2050", "2075", "2100"), each = n_ages)
), aes(x = Age)) +
  geom_line(aes(y = Prevalence_diff)) +
  facet_wrap(~Year) +
  labs(x = "Age (years)", 
       y = "Difference in age-specific prevalence\nbetween Standard of Care and Treatment (%)") +
  ylim(0, 4) +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot age-specific incidence of Sicker state by strategy and for select years 
# (2023, 2050, 2075, 2099)
ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Incidence_SoC = c(l_out_SoC$m_inc_age[, "2023"], l_out_SoC$m_inc_age[, "2050"],
                    l_out_SoC$m_inc_age[, "2075"], l_out_SoC$m_inc_age[, "2099"])*1000,
  Incidence_Trt = c(l_out_Trt$m_inc_age[, "2023"], l_out_Trt$m_inc_age[, "2050"],
                    l_out_Trt$m_inc_age[, "2075"], l_out_Trt$m_inc_age[, "2099"])*1000,
  Year = rep(c("2023", "2050", "2075", "2099"), each = n_ages)
), aes(x = Age)) +
  geom_line(aes(y = Incidence_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Incidence_Trt, color = "Treatment", linetype = "Treatment")) +
  facet_wrap(~Year) +
  labs(x = "Age (years)", y = "Age-specific incidence (per 1,000 person-years)", 
       color = "Strategy", linetype = "Strategy") +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    labels = c("0", "25", "50", "75", "100+")
  ) +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot difference in age-specific incidence of Sicker state between strategies 
# for select years (2023, 2050, 2075, 2099)
ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Incidence_diff = c(l_out_SoC$m_inc_age[, "2023"] - l_out_Trt$m_inc_age[, "2023"],
                     l_out_SoC$m_inc_age[, "2050"] - l_out_Trt$m_inc_age[, "2050"],
                     l_out_SoC$m_inc_age[, "2075"] - l_out_Trt$m_inc_age[, "2075"],
                     l_out_SoC$m_inc_age[, "2099"] - l_out_Trt$m_inc_age[, "2099"])*1000,
  Year = rep(c("2023", "2050", "2075", "2099"), each = n_ages)
), aes(x = Age)) +
  geom_line(aes(y = Incidence_diff)) +
  facet_wrap(~Year) +
  labs(x = "Age (years)", y = "Difference in age-specific incidence (per 1,000 person-years)
       between Standard of Care and Treatment") +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot age-adjusted prevalence of Sicker state by strategy
ggplot(data = data.frame(Year = as.numeric(v_names_years), 
                         Prevalence_SoC = v_prev_adj_SoC*100, 
                         Prevalence_Trt = v_prev_adj_Trt*100), 
       aes(x = Year)) +
  geom_line(aes(y = Prevalence_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Prevalence_Trt, color = "Treatment",
                linetype = "Treatment")) +
  labs(x = "Year", y = "Age-adjusted prevalence (%)", color = "Strategy",
       linetype = "Strategy") +
  ylim(0, 4) +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot age-adjusted incidence of Sicker state by strategy
ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Incidence_SoC = v_inc_adj_SoC*1000,
  Incidence_Trt = v_inc_adj_Trt*1000), 
  aes(x = Year)) +
  geom_line(aes(y = Incidence_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Incidence_Trt, color = "Treatment",
                linetype = "Treatment")) +
  labs(x = "Year", y = "Age-adjusted incidence\n(per 1,000 person-years)",
       color = "Strategy", linetype = "Strategy") +
  ylim(0, 4) +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot annual incident Sicker cases by strategy
v_inc_cases_SoC <- colSums(l_out_SoC$m_inc_n) # incident cases under SoC by year
v_inc_cases_Trt <- colSums(l_out_Trt$m_inc_n) # incident cases under Trt by year

ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Incident_cases_SoC = v_inc_cases_SoC,
  Incident_cases_Trt = v_inc_cases_Trt), 
  aes(x = Year)) +
  geom_line(aes(y = Incident_cases_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Incident_cases_Trt, color = "Treatment",
                linetype = "Treatment")) +
  labs(x = "Year", y = "Annual incident cases (millions)", color = "Strategy",
       linetype = "Strategy") +
  scale_y_continuous(
    labels = function(x) x / 1e6,
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.05, 0.95),
        legend.justification = c("left", "top"),
        legend.background = element_blank(),
        text = element_text(size = 18),
        axis.text.x = element_text(margin = margin(t = 8)),
        axis.text.y = element_text(margin = margin(r = 8)),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot cumulative cases averted by Trt vs. SoC
v_cum_cases_averted <- cumsum(v_inc_cases_SoC - v_inc_cases_Trt)

ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Cumulative_cases_averted = v_cum_cases_averted), 
  aes(x = Year, y = Cumulative_cases_averted)) +
  geom_line() +
  labs(x = "Year", y = "Cumulative cases averted,\nTreatment vs. Standard of Care (millions)") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-6)
  ) +
  theme_minimal() +
  theme(text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot population size by strategy and year
v_pop_SoC <- colSums(l_out_SoC$m_alive) # living population under SoC by year
v_pop_Trt <- colSums(l_out_Trt$m_alive) # living population under Trt by year

ggplot(data = data.frame(
  Year = as.numeric(v_names_years),
  Pop_SoC = v_pop_SoC,
  Pop_Trt = v_pop_Trt), 
  aes(x = Year)) +
  geom_line(aes(y = Pop_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Pop_Trt, color = "Treatment", linetype = "Treatment")) +
  labs(x = "Year", y = "Total population size (millions)", color = "Strategy",
       linetype = "Strategy") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-6)
  ) +
  theme_minimal() +
  theme(text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot modeled population size vs Census projections by year
ggplot(data = data.frame(
  Year = as.numeric(v_names_years),
  Pop_SoC = v_pop_SoC,
  Pop_Census = colSums(m_pop_census)), 
  aes(x = Year)) +
  geom_line(aes(y = Pop_SoC, color = "Modeled population\n(Standard of Care)",
                linetype = "Modeled population\n(Standard of Care)")) +
  geom_line(aes(y = Pop_Census, color = "US Census projections",
                linetype = "US Census projections")) +
  labs(x = "Year", y = "Total population size (millions)", color = "Population projection",
       linetype = "Population projection") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-6)
  ) +
  scale_color_discrete(limits = rev) +
  scale_linetype_discrete(limits = rev) +
  theme_minimal() +
  theme(text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot birth cohort-specific survival by strategy
ggplot(data = data.frame(
  Age = 0:77,
  Birth_surv_SoC = l_out_SoC$v_birth_surv,
  Birth_surv_Trt = l_out_Trt$v_birth_surv),
  aes(x = Age)) +
  geom_line(aes(y = Birth_surv_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Birth_surv_Trt, color = "Treatment",
                linetype = "Treatment")) +
  labs(x = "Age", y = "Birth cohort-specific survival", color = "Strategy",
       linetype = "Strategy") +
  theme_minimal()

# Plot period-specific survival by strategy
ggplot(data = data.frame(
  Age = 0:100,
  Period_surv_SoC = l_out_SoC$v_period_surv,
  Period_surv_Trt = l_out_Trt$v_period_surv),
  aes(x = Age)) +
  geom_line(aes(y = Period_surv_SoC, color = "Standard of Care",
                linetype = "Standard of Care")) +
  geom_line(aes(y = Period_surv_Trt, color = "Treatment",
                linetype = "Treatment")) +
  labs(x = "Age", y = "Period-specific survival", color = "Strategy",
       linetype = "Strategy") +
  theme_minimal()

# Hexamap: age-specific prevalence of Sicker state for SoC & Treatment
library("hexamap")
hexamap(l_out_SoC$m_prev_age*100,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific prevalence under SoC (%)",
        label_size = 0.6)
hexamap(l_out_Trt$m_prev_age*100,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific prevalence under Treatment (%)",
        label_size = 0.6)
hexamap((l_out_SoC$m_prev_age - l_out_Trt$m_prev_age)*100, # absolute difference
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Difference in\nage-specific prevalence (%)",
        label_size = 0.6)

# Hexamap: age-specific incidence of Sicker state for SoC & Treatment
hexamap(l_out_SoC$m_inc_age*1000,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific incidence\n(per 1,000 person-years)\nunder SoC",
        label_size = 0.6)
hexamap(l_out_Trt$m_inc_age*1000,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific incidence\n(per 1,000 person-years)\nunder Treatment",
        label_size = 0.6)
hexamap((l_out_SoC$m_inc_age - l_out_Trt$m_inc_age)*1000, # absolute difference
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Difference in\nage-specific incidence\n(per 1,000 person-years)",
        label_size = 0.6)

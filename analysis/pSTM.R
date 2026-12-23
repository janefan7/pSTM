################################################################################
######  Population State-Transition Models (pSTMs): The Sick-Sicker Model  #####
######  A Matrix Implementation  ###############################################
################################################################################

#* This code accompanies the manuscript 'A Tutorial on Population State-Transition 
#* Models in R: Modeling Open Populations by Age and Calendar Year'. We build a 
#* Sick-Sicker pSTM that compares key epidemiological outcomes between a hypothetical 
#* Standard of Care (SoC) and treatment, incorporating population counts, births, 
#* and mortality rate data from the US Census Bureau for 2023-2100. 

#* Manuscript authors:
#* - Jane Fan
#* - Eline Krijkamp
#* - Hawre Jalal
#* - Petros Pechlivanoglou
#* - Jeremy D. Goldhaber-Fiebert
#* - Fernando Alarid-Escudero

#* Please cite the manuscript when using this code
#* This tutorial used:
#* R version 4.6.2 (2026-10-29)
#* Platform: x86_64-apple-darwin20 (64-bit)
#* Running under: macOS 15.7.9
#* RStudio: Version 2026.10.1+239 (2026.10.1+239)
################################################################################

#******************************************************************************
### MATRIX POPULATION POLICY STATE-TRANSITION MODEL ####
#******************************************************************************

# Clear memory (removes all existing variables from the workspace)
rm(list = ls()) 

#******************************************************************************
# 01 Load packages ------------------------------------------------------------
#******************************************************************************
library(ggplot2)
library(scales) #for pretty_breaks
library("hexamap")

# Package environment management with renv
# renv::restore()  # Restore package versions after cloning or downloading the repository
# renv::snapshot() # Update the lockfile after adding or updating package dependencies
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
n_t_cycle_length <- 1                #* cycle length, in years (Delta t). Age classes,
                                     #* calendar years and Census inputs are annual: a monthly
                                     #* model also needs monthly ages and inputs (Section 2)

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
v_select_pop <- with(df_pop, SEX == 0 & ORIGIN == 0 & RACE == 0 & YEAR >= n_year_min)
m_pop_census <- t(as.matrix(df_pop[v_select_pop, paste0("POP_", n_age_min:n_age_max)]))
dimnames(m_pop_census) <- list(v_names_ages, v_names_years)

# Census births by year (total race and Hispanic origin / sex)
v_select_births <- with(df_births, RACE_HISP == 0 & SEX == 0)
df_births_final <- df_births[v_select_births, c("YEAR", "BIRTHS")]
v_newborns      <- matrix(data = df_births_final$BIRTHS, 
                          nrow = 1, 
                          ncol = n_years, 
                          dimnames = list("newborns", v_names_years))

# Census age-specific all-cause death rates by age and year
# (total nativity / sex / race and Hispanic origin)
# Note: the Census file reports rates to 4 decimals, so a few low-mortality cells are
# exactly 0 (ages 10-12 in 2097-2100); the effect on results is negligible
v_select_mort <- with(df_mort_rate, NATIVITY == 0 & SEX == 0 & GROUP == 0)
m_r_death_all <- t(as.matrix(df_mort_rate[v_select_mort, 
                                          paste0("ASDR_", n_age_min:n_age_max)]))
dimnames(m_r_death_all) <- list(v_names_ages, v_names_years)

#******************************************************************************
# 04 Model parameters ---------------------------------------------------------
#******************************************************************************
# Load post-processing functions
source("R/functions.R")

# Disease onset: Gompertz in age, log-linear in calendar year
r_HS1_birth  <- 0.001            #* onset rate at age 0 (alpha)
r_HS1_age100 <- 0.15             #* onset rate at age 100
n_beta_age   <- log(r_HS1_age100 / r_HS1_birth) / (n_age_max - n_age_min)
n_beta_year  <- log(1.01)        #* 1% relative increase per calendar year

m_r_HS1 <- r_HS1_birth * outer(exp(n_beta_age * (n_age_min:n_age_max)),
                               exp(n_beta_year * (0:(n_years - 1))))
dimnames(m_r_HS1) <- list(v_names_ages, v_names_years)

r_S1H       <- 0.500             #* recovery rate      S1 -> H
r_S1S2      <- 0.105             #* progression rate   S1 -> S2
hr_S1       <- 3                 #* HR of death in S1 vs. H
hr_S2       <- 10                #* HR of death in S2 vs. H
hr_S1S2_Trt <- 0.6               #* treatment effect on S1 -> S2

m_r_death_H  <- m_r_death_all       #* mortality rate in H (background mortality)
m_r_death_S1 <- m_r_death_H * hr_S1 #* mortality rate in S1
m_r_death_S2 <- m_r_death_H * hr_S2 #* mortality rate in S2
delta_t      <- n_t_cycle_length    #* cycle length in years

#******************************************************************************
# 05 Run model ----------------------------------------------------------------
#******************************************************************************
# 05.1 Create transition probability arrays for standard of care (SoC) and treatment (Trt)
l_P_SoC <- f_create_transition_array(m_r_HS1,
                                     m_r_death_H,
                                     r_S1H, r_S1S2,
                                     hr_S1, hr_S2,
                                     hr_S1S2_Trt = 1,
                                     n_t_cycle_length = n_t_cycle_length)

l_P_Trt <- f_create_transition_array(m_r_HS1,
                                     m_r_death_H,
                                     r_S1H, r_S1S2,
                                     hr_S1, hr_S2,
                                     hr_S1S2_Trt = hr_S1S2_Trt,
                                     n_t_cycle_length = n_t_cycle_length)

# Store elements returned from f_create_transition_array()
a_P_SoC        <- l_P_SoC$a_P
a_P_Trt        <- l_P_Trt$a_P
m_r_H_tot      <- l_P_SoC$m_r_H_tot
m_r_S1_tot_SoC <- l_P_SoC$m_r_S1_tot
m_r_S1_tot_Trt <- l_P_Trt$m_r_S1_tot
r_S1S2_Trt     <- l_P_Trt$r_S1S2_Trt

# 05.2 Burn-in
# Load `f_burn_in` function from R/functions.R file to obtain initial population 
# after burn-in period
m_init <- f_burn_in(a_P = a_P_SoC, v_pop_target = m_pop_census[, 1],
                    v_newborns_burn_in = v_newborns[1], n_burn = 200)

# 05.3 Run pSTM for SoC and Trt
l_SoC <- f_run_pop_model(a_P_SoC, m_init, v_newborns, 
                         v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0),
                         open_top = TRUE, track_transitions = TRUE)

l_Trt <- f_run_pop_model(a_P_Trt, m_init, v_newborns,
                         v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0),
                         open_top = TRUE, track_transitions = TRUE)

# Population accounting (Section 2): alive + dead = initial population + cumulative births
v_total_expected <- sum(m_init) + cumsum(c(0, v_newborns[-1]))
stopifnot(max(abs(apply(l_SoC$a_M, 3, sum) - v_total_expected)) / max(v_total_expected) < 1e-12,
          max(abs(apply(l_Trt$a_M, 3, sum) - v_total_expected)) / max(v_total_expected) < 1e-12)

# 05.4 Obtain synthetic population traces for period-specific survival and life expectancy
# for SoC and Trt
l_synthetic_SoC <- f_run_pop_model_synthetic(a_P_SoC,
                                             v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0))

l_synthetic_Trt <- f_run_pop_model_synthetic(a_P_Trt,
                                             v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0))

l_SoC <- c(l_SoC, l_synthetic_SoC)
l_Trt <- c(l_Trt, l_synthetic_Trt)

#******************************************************************************
# 06 Generate outcomes --------------------------------------------------------
#******************************************************************************
# 06.1 Crude and age-specific prevalence and incidence + survival + 
# restricted life expectancy outcomes for SoC and Trt
# Using 2023 transition rates 
l_out_SoC_2023 <- f_outcomes(l_SoC, n_ages, n_cycles, birth_year = 1, 
                             period_year = 1,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_SoC,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2 + m_r_death_S1,
                             n_t_cycle_length = n_t_cycle_length,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"))

l_out_Trt_2023 <- f_outcomes(l_Trt, n_ages, n_cycles, birth_year = 1, 
                             period_year = 1,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_Trt,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2_Trt + m_r_death_S1,
                             n_t_cycle_length = n_t_cycle_length,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"))


# Using 2100 transition rates
l_out_SoC_2100 <- f_outcomes(l_SoC, n_ages, n_cycles, birth_year = 1, 
                             period_year = n_years,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_SoC,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2 + m_r_death_S1,
                             n_t_cycle_length = n_t_cycle_length,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"))

l_out_Trt_2100 <- f_outcomes(l_Trt, n_ages, n_cycles, birth_year = 1, 
                             period_year = n_years,
                             m_r_H_tot = m_r_H_tot, m_r_S1_tot = m_r_S1_tot_Trt,
                             m_q_H = m_r_death_H, 
                             m_q_S1 = r_S1S2_Trt + m_r_death_S1,
                             n_t_cycle_length = n_t_cycle_length,
                             v_states_dis = "S2", v_states_risk = c("H", "S1"))

# Make a renamed copy for ease of use in obtaining outcomes 
# Note: the "_2023 or _2100" indexing is only needed when obtaining period-specific 
# survival and corresponding restricted life expectancy to distinguish between the use of 
# 2023 and 2100 transition rates
l_out_SoC <- l_out_SoC_2023
l_out_Trt <- l_out_Trt_2023

l_out_SoC$v_prev_crude  # crude prevalence
l_out_Trt$v_prev_crude

l_out_SoC$v_inc_crude   # crude incidence
l_out_Trt$v_inc_crude

l_out_SoC$m_prev_age    # age-specific prevalence
l_out_Trt$m_prev_age

l_out_SoC$m_inc_age     # age-specific incidence
l_out_Trt$m_inc_age

l_out_SoC$v_period_surv # period-specific survival (2023 transition rates)
l_out_Trt$v_period_surv

l_out_SoC$v_birth_surv  # birth cohort-specific survival
l_out_Trt$v_birth_surv

l_out_SoC$restr_le_period # period-specific restricted life expectancy (2023 transition rates)
l_out_Trt$restr_le_period

l_out_SoC$restr_le_birth  # birth cohort-specific restricted life expectancy (2023 rates)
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
prev_part  <- sum(rowMeans(m_w) * (m_p[, 2] - m_p[, 1]))
struc_part <- sum(rowMeans(m_p) * (m_w[, 2] - m_w[, 1])) # sums to the crude change

# Contributions of age-specific prevalence and age structure
tot_change         <- prev_part + struc_part
prev_contribution  <- (prev_part / tot_change)  * 100
struc_contribution <- (struc_part / tot_change) * 100

# 06.5 Visualizations
# Save figures
dir.create("figs", showWarnings = FALSE)

# Plot crude prevalence of Sicker state by strategy and year
gg_prev_crude <- ggplot(data = data.frame(Year = as.numeric(v_names_years), 
                         Prevalence_SoC = l_out_SoC$v_prev_crude * 100, 
                         Prevalence_Trt = l_out_Trt$v_prev_crude * 100), 
       aes(x = Year)) + 
  geom_line(aes(y = Prevalence_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Prevalence_Trt, color = "Treatment", linetype = "Treatment"),
            linewidth = 1) +
  labs(x = "Calendar year", y = "Crude prevalence (%)", color = "Strategy",
       linetype = "Strategy") +
  ylim(0, 5) +
  theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.05, 0.95),
        legend.justification = c("left", "top"),
        legend.background = element_blank(),
        legend.key.width = unit(1, "cm"),
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_prev_crude
ggsave("figs/crude_prev.png", gg_prev_crude, width = 6.5, height = 5, dpi = 300) # for README

# Plot crude incidence of Sicker state by strategy and year
gg_inc_crude <- ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Incidence_SoC = l_out_SoC$v_inc_crude * 1000,
  Incidence_Trt = l_out_Trt$v_inc_crude * 1000), 
  aes(x = Year)) + 
  geom_line(aes(y = Incidence_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Incidence_Trt, color = "Treatment",
                linetype = "Treatment"), linewidth = 1) +
  labs(x = "Calendar year", y = "Crude incidence\n(per 1,000 person-years)",
       color = "Strategy", linetype = "Strategy") +
  ylim(0, 5) +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_inc_crude
ggsave("figs/crude_inc.png", gg_inc_crude, width = 6.5, height = 5, dpi = 300)

# Plot age-specific prevalence of Sicker state by strategy and for select years 
# (2023, 2050, 2075, 2100)
gg_prev_age <- ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Prevalence_SoC = c(l_out_SoC$m_prev_age[, "2023"], l_out_SoC$m_prev_age[, "2050"],
                     l_out_SoC$m_prev_age[, "2075"], l_out_SoC$m_prev_age[, "2100"]) * 100,
  Prevalence_Trt = c(l_out_Trt$m_prev_age[, "2023"], l_out_Trt$m_prev_age[, "2050"],
                     l_out_Trt$m_prev_age[, "2075"], l_out_Trt$m_prev_age[, "2100"]) * 100,
  Year = rep(c("2023", "2050", "2075", "2100"), each = n_ages)), aes(x = Age)) +
  geom_line(aes(y = Prevalence_SoC, color = "Standard of Care", 
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Prevalence_Trt, color = "Treatment", linetype = "Treatment"),
            linewidth = 1) +
  facet_wrap(~Year) +
  labs(x = "Age (in years)", y = "Age-specific prevalence (%)", color = "Strategy",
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
  theme(legend.position = "inside", legend.position.inside = c(0.05, 0.95),
        legend.justification = c("left", "top"),
        legend.key.width = unit(1, "cm"),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_prev_age
ggsave("figs/age_prev.png", gg_prev_age, width = 6.5, height = 5, dpi = 300)

# Plot difference in age-specific prevalence of Sicker state between strategies 
# for select years (2023, 2050, 2075, 2100)
ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Prevalence_diff = c(l_out_SoC$m_prev_age[, "2023"] - l_out_Trt$m_prev_age[, "2023"], 
                      l_out_SoC$m_prev_age[, "2050"] - l_out_Trt$m_prev_age[, "2050"],
                      l_out_SoC$m_prev_age[, "2075"] - l_out_Trt$m_prev_age[, "2075"],
                      l_out_SoC$m_prev_age[, "2100"] - l_out_Trt$m_prev_age[, "2100"]) * 100,
  Year = rep(c("2023", "2050", "2075", "2100"), each = n_ages)
), aes(x = Age)) +
  geom_line(aes(y = Prevalence_diff), linewidth = 1) +
  facet_wrap(~Year) +
  labs(x = "Age (in years)", 
       y = "Difference in age-specific prevalence\nbetween Standard of Care and Treatment\n(percentage points)") +
  ylim(0, 5) +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot age-specific incidence of Sicker state by strategy and for select years 
# (2023, 2050, 2075, 2099)
gg_inc_age <- ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Incidence_SoC = c(l_out_SoC$m_inc_age[, "2023"], l_out_SoC$m_inc_age[, "2050"],
                    l_out_SoC$m_inc_age[, "2075"], l_out_SoC$m_inc_age[, "2099"]) * 1000,
  Incidence_Trt = c(l_out_Trt$m_inc_age[, "2023"], l_out_Trt$m_inc_age[, "2050"],
                    l_out_Trt$m_inc_age[, "2075"], l_out_Trt$m_inc_age[, "2099"]) * 1000,
  Year = rep(c("2023", "2050", "2075", "2099"), each = n_ages)), aes(x = Age)) +
  geom_line(aes(y = Incidence_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Incidence_Trt, color = "Treatment", linetype = "Treatment"),
            linewidth = 1) +
  facet_wrap(~Year) +
  labs(x = "Age (in years)", y = "Age-specific incidence (per 1,000 person-years)", 
       color = "Strategy", linetype = "Strategy") +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    labels = c("0", "25", "50", "75", "100+")
  ) +
  ylim(0, 25) +
  theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.05, 0.95),
        legend.justification = c("left", "top"),
        legend.key.width = unit(1, "cm"),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_inc_age
ggsave("figs/age_inc.png", gg_inc_age, width = 6.5, height = 5, dpi = 300)

# Plot difference in age-specific incidence of Sicker state between strategies 
# for select years (2023, 2050, 2075, 2099)
ggplot(data = data.frame(
  Age = rep(n_age_min:n_age_max, times = 4),
  Incidence_diff = c(l_out_SoC$m_inc_age[, "2023"] - l_out_Trt$m_inc_age[, "2023"],
                     l_out_SoC$m_inc_age[, "2050"] - l_out_Trt$m_inc_age[, "2050"],
                     l_out_SoC$m_inc_age[, "2075"] - l_out_Trt$m_inc_age[, "2075"],
                     l_out_SoC$m_inc_age[, "2099"] - l_out_Trt$m_inc_age[, "2099"]) * 1000,
  Year = rep(c("2023", "2050", "2075", "2099"), each = n_ages)
), aes(x = Age)) +
  geom_line(aes(y = Incidence_diff), linewidth = 1) +
  facet_wrap(~Year) +
  labs(x = "Age (in years)", y = "Difference in age-specific incidence (per 1,000 person-years)
       between Standard of Care and Treatment") +
  ylim(0, 10) +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot age-adjusted prevalence of Sicker state by strategy
gg_prev_adj <- ggplot(data = data.frame(Year = as.numeric(v_names_years), 
                         Prevalence_SoC = v_prev_adj_SoC * 100, 
                         Prevalence_Trt = v_prev_adj_Trt * 100), 
       aes(x = Year)) +
  geom_line(aes(y = Prevalence_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Prevalence_Trt, color = "Treatment",
                linetype = "Treatment"), linewidth = 1) +
  labs(x = "Calendar year", y = "Age-adjusted prevalence (%)", color = "Strategy",
       linetype = "Strategy") +
  ylim(0, 5) +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_prev_adj
ggsave("figs/adj_prev.png", gg_prev_adj, width = 6.5, height = 5, dpi = 300)

# Plot age-adjusted incidence of Sicker state by strategy
gg_inc_adj <- ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Incidence_SoC = v_inc_adj_SoC * 1000,
  Incidence_Trt = v_inc_adj_Trt * 1000), 
  aes(x = Year)) +
  geom_line(aes(y = Incidence_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Incidence_Trt, color = "Treatment",
                linetype = "Treatment"), linewidth = 1) +
  labs(x = "Calendar year", y = "Age-adjusted incidence\n(per 1,000 person-years)",
       color = "Strategy", linetype = "Strategy") +
  ylim(0, 5) +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_inc_adj
ggsave("figs/adj_inc.png", gg_inc_adj, width = 6.5, height = 5, dpi = 300)

# Plot annual incident Sicker cases by strategy
v_inc_cases_SoC <- colSums(l_out_SoC$m_inc_n) # incident cases under SoC by year
v_inc_cases_Trt <- colSums(l_out_Trt$m_inc_n) # incident cases under Trt by year

gg_inc_cases <- ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Incident_cases_SoC = v_inc_cases_SoC,
  Incident_cases_Trt = v_inc_cases_Trt), 
  aes(x = Year)) +
  geom_line(aes(y = Incident_cases_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Incident_cases_Trt, color = "Treatment",
                linetype = "Treatment"), linewidth = 1) +
  labs(x = "Calendar year", y = "Annual incident cases (millions)", color = "Strategy",
       linetype = "Strategy") +
  scale_y_continuous(limits = c(0, 1.5e6), 
                     labels = function(x) x / 1e6) +
  theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.05, 0.95),
        legend.justification = c("left", "top"),
        legend.key.width = unit(1, "cm"),
        legend.background = element_blank(),
        text = element_text(size = 18),
        axis.text.x = element_text(margin = margin(t = 8)),
        axis.text.y = element_text(margin = margin(r = 8)),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_inc_cases
ggsave("figs/inc_cases.png", gg_inc_cases, width = 6.5, height = 5, dpi = 300)

# Plot cumulative cases averted by Trt vs. SoC
v_cum_cases_averted <- cumsum(v_inc_cases_SoC - v_inc_cases_Trt)

gg_cum_cases_averted <- ggplot(data = data.frame(
  Year = as.numeric(v_names_years[-length(v_names_years)]),
  Cumulative_cases_averted = v_cum_cases_averted), 
  aes(x = Year, y = Cumulative_cases_averted)) +
  geom_line() +
  labs(x = "Calendar year", y = "Cumulative cases averted (millions),\nTreatment vs. Standard of Care") +
  scale_y_continuous(limits = c(0, 30e6),
                     labels = scales::label_number(scale = 1e-6)) +
  theme_minimal() +
  theme(text = element_text(size = 18),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_cum_cases_averted
ggsave("figs/cum_cases_averted.png", gg_cum_cases_averted, width = 6.5, height = 5, dpi = 300)

# Plot population size by strategy and year
v_pop_SoC <- colSums(l_out_SoC$m_alive) # living population under SoC by year
v_pop_Trt <- colSums(l_out_Trt$m_alive) # living population under Trt by year

ggplot(data = data.frame(
  Year = as.numeric(v_names_years),
  Pop_SoC = v_pop_SoC,
  Pop_Trt = v_pop_Trt), 
  aes(x = Year)) +
  geom_line(aes(y = Pop_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Pop_Trt, color = "Treatment", linetype = "Treatment"),
            linewidth = 1) +
  labs(x = "Calendar year", y = "Total population size (millions)", color = "Strategy",
       linetype = "Strategy") +
  scale_y_continuous(limits = c(280e6, 340e6),
                     labels = scales::label_number(scale = 1e-6)) +
  theme_minimal() +
  theme(text = element_text(size = 14),
        legend.position = "inside", legend.position.inside = c(0.05, 0.05),
        legend.justification = c("left", "bottom"),
        legend.key.width = unit(1, "cm"),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot modeled population size vs Census projections by year
gg_pop_compare <- ggplot(data = data.frame(
  Year = as.numeric(v_names_years),
  Pop_SoC = v_pop_SoC,
  Pop_Census = colSums(m_pop_census)), 
  aes(x = Year)) +
  geom_line(aes(y = Pop_SoC, color = "Modeled population\n(Standard of Care)",
                linetype = "Modeled population\n(Standard of Care)"),
            linewidth = 1) +
  geom_line(aes(y = Pop_Census, color = "US Census projections",
                linetype = "US Census projections"),
            linewidth = 1) +
  labs(x = "Calendar year", y = "Total population size (millions)", 
       color = "Population projection",
       linetype = "Population projection") +
  scale_y_continuous(limits = c(275e6, 400e6),
                     labels = scales::label_number(scale = 1e-6)) +
  scale_color_discrete(limits = rev) +
  scale_linetype_discrete(limits = rev) +
  theme_minimal() +
  theme(text = element_text(size = 14),
        legend.position = "inside", legend.position.inside = c(0.05, 0.05),
        legend.justification = c("left", "bottom"),
        legend.key.width = unit(1, "cm"),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))
gg_pop_compare
ggsave("figs/pop_compare.png", gg_pop_compare, width = 6.5, height = 5, dpi = 300)

# Plot birth cohort-specific survival by strategy
ggplot(data = data.frame(
  Age = seq_along(l_out_SoC$v_birth_surv) - 1, # tau = 0, ..., H^B
  Birth_surv_SoC = l_out_SoC$v_birth_surv,
  Birth_surv_Trt = l_out_Trt$v_birth_surv),
  aes(x = Age)) +
  geom_line(aes(y = Birth_surv_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Birth_surv_Trt, color = "Treatment",
                linetype = "Treatment"), linewidth = 1) +
  labs(x = "Age (in years)", y = "Birth cohort-specific survival", color = "Strategy",
       linetype = "Strategy") +
  ylim(0, 1) +
  theme_minimal() +
  theme(text = element_text(size = 14),
        legend.position = "inside", legend.position.inside = c(0.05, 0.05),
        legend.justification = c("left", "bottom"),
        legend.key.width = unit(1, "cm"),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Plot period-specific survival by strategy
ggplot(data = data.frame(
  Age = seq_along(l_out_SoC$v_period_surv) - 1, # tau = 0, ..., H^P
  Period_surv_SoC = l_out_SoC$v_period_surv,
  Period_surv_Trt = l_out_Trt$v_period_surv),
  aes(x = Age)) +
  geom_line(aes(y = Period_surv_SoC, color = "Standard of Care",
                linetype = "Standard of Care"), linewidth = 1) +
  geom_line(aes(y = Period_surv_Trt, color = "Treatment",
                linetype = "Treatment"), linewidth = 1) +
  labs(x = "Age (in years)", y = "Period-specific survival", color = "Strategy",
       linetype = "Strategy") +
  ylim(0, 1) +
  theme_minimal() +
  theme(text = element_text(size = 14),
        legend.position = "inside", legend.position.inside = c(0.05, 0.05),
        legend.justification = c("left", "bottom"),
        legend.key.width = unit(1, "cm"),
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 10)))

# Hexamap: age-specific prevalence of Sicker state for SoC & Trt
hexamap(l_out_SoC$m_prev_age * 100,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific prevalence\nunder SoC (%)",
        label_size = 0.6)

hexamap(l_out_Trt$m_prev_age * 100,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific prevalence\nunder Treatment (%)",
        label_size = 0.6)

png("figs/hexamap_prev.png", width = 6.5, height = 6, units = "in", res = 300)
hexamap((l_out_SoC$m_prev_age - l_out_Trt$m_prev_age) * 100, # absolute difference
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Difference in\nage-specific prevalence\n(percentage points)",
        label_size = 0.6)
invisible(dev.off())

# Hexamap: age-specific incidence of Sicker state for SoC & Trt
hexamap(l_out_SoC$m_inc_age * 1000,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific incidence\n(per 1,000 person-years)\nunder SoC",
        label_size = 0.6)

hexamap(l_out_Trt$m_inc_age * 1000,
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Age-specific incidence\n(per 1,000 person-years)\nunder Treatment",
        label_size = 0.6)

png("figs/hexamap_inc.png", width = 6.5, height = 6, units = "in", res = 300)
hexamap((l_out_SoC$m_inc_age - l_out_Trt$m_inc_age) * 1000, # absolute difference
        first_age = 0,
        first_period = n_year_min,
        interval = 1,
        isoline_interval = 5,
        title_text = "",
        scale_units = "Difference in\nage-specific incidence\n(per 1,000 person-years)",
        label_size = 0.6)
invisible(dev.off())

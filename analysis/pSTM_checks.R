################################################################################
######  Model checks reported in the manuscript                           #####
################################################################################

#* This script reproduces the model checks whose results are reported in the
#* manuscript, so that every number in the paper can be regenerated from the
#* repository:
#*   1. Conditional-on-surviving vs. competing risks transition probabilities
#*      (Section "Comparison with the conditional-on-surviving construction").
#*   2. Burn-in length: rho, the first iteration at which the tolerance is
#*      met, and convergence at K = 200
#*      (Section on the initial state matrix).
#*   3. Demographic validation: population accounting, modeled vs. Census
#*      population, and excess deaths from applying hazard ratios to all-cause
#*      mortality (Section "Demographic validation").
#*   4. Reconciling state-specific and all-cause mortality (Appendix E):
#*      population gain by 2100 when the Healthy-state death rate is solved for.
#*
#* Run analysis/pSTM.R first; this script uses its objects.

#******************************************************************************
# 01 Check required objects ----------------------------------------------------
#******************************************************************************
v_required <- c("a_P_SoC", "a_P_Trt", "m_init", "m_pop_census", "v_newborns",
                "v_birth_state", "m_r_HS1", "m_r_death_all", "m_r_death_H",
                "r_S1H", "r_S1S2", "hr_S1", "hr_S2", "delta_t", "n_ages",
                "n_cycles", "v_names_states", "v_names_alive", "v_names_years",
                "l_SoC", "l_Trt", "f_run_pop_model")
stopifnot("Run analysis/pSTM.R first" = all(sapply(v_required, exists)))

#******************************************************************************
# 02 Validity of the transition probability arrays -----------------------------
#******************************************************************************
## Every row of P(a, c_t) must sum to 1 for both strategies
n_max_dev_rows <- max(abs(apply(a_P_SoC, c(1, 3, 4), sum) - 1),
                      abs(apply(a_P_Trt, c(1, 3, 4), sum) - 1))
stopifnot(n_max_dev_rows < 1e-12)
## All probabilities must lie in [0, 1]
stopifnot(all(a_P_SoC >= 0 & a_P_SoC <= 1), all(a_P_Trt >= 0 & a_P_Trt <= 1))

#******************************************************************************
# 03 Conditional-on-surviving vs. competing risks (H -> S1, year 2023) ----------
#******************************************************************************
#* Competing risks (Equation for cause-specific transition probabilities):
#*   p_HS1 = r_HS1 / (r_HS1 + mu_H) * (1 - exp(-(r_HS1 + mu_H) * dt))
#* Conditional on surviving: survive death first, then experience onset:
#*   p_HS1_cond = exp(-mu_H * dt) * (1 - exp(-r_HS1 * dt))
v_ages_cond <- c(60, 90, 100)
v_r_HS1_2023  <- m_r_HS1[v_ages_cond + 1, 1]
v_r_dth_2023  <- m_r_death_H[v_ages_cond + 1, 1]
v_r_tot_2023  <- v_r_HS1_2023 + v_r_dth_2023
v_p_HS1_comp  <- v_r_HS1_2023 / v_r_tot_2023 * (1 - exp(-v_r_tot_2023 * delta_t))
v_p_HS1_cond  <- exp(-v_r_dth_2023 * delta_t) * (1 - exp(-v_r_HS1_2023 * delta_t))
## Check that the competing risks values are the ones in the model
stopifnot(isTRUE(all.equal(unname(v_p_HS1_comp),
                           unname(a_P_SoC["H", "S1", v_ages_cond + 1, 1]))))
df_cond_vs_comp <- data.frame(
  Age              = v_ages_cond,
  p_HS1_competing  = v_p_HS1_comp,
  p_HS1_conditional = v_p_HS1_cond,
  Understated_pct  = round(100 * (1 - v_p_HS1_cond / v_p_HS1_comp), 1))
#* Manuscript: understated by 0.4% at age 60, 6.4% at age 90, 17.3% at age 100
df_cond_vs_comp

#******************************************************************************
# 04 Burn-in length ------------------------------------------------------------
#******************************************************************************
## 04.1 rho: largest eigenvalue modulus of the living-state block of P(100+, 2023)
n_rho <- max(Mod(eigen(a_P_SoC[v_names_alive, v_names_alive, n_ages, 1])$values))
#* rho is the long-run annual survival of the open 100+ class (between the
#* state-specific survival probabilities at that age).
#* Manuscript: about two-thirds of the 100+ class survive each year
round(n_rho, 3)

## 04.2 Convergence: change in age-specific state proportions between iterations
n_burn <- 200
n_eps  <- 1e-10 # tolerance
a_P_2023 <- a_P_SoC[, , , 1, drop = FALSE]
a_M_burn <- f_run_pop_model(a_P_2023,
                            m_init = cbind(H = m_pop_census[, 1], S1 = 0, S2 = 0, D = 0),
                            v_newborns = rep(v_newborns[1], n_burn + 1),
                            v_birth_state = v_birth_state,
                            open_top = TRUE, track_transitions = FALSE)$a_M
## Proportions among the living, by age, at each burn-in iteration
f_prop_alive <- function(m) m[, v_names_alive] / rowSums(m[, v_names_alive])
#* v_max_change[k]: largest change in any proportion between iterations k - 1
#* and k (slice 1 of a_M_burn is iteration 0, slice k + 1 is iteration k)
v_max_change <- sapply(2:(n_burn + 1), function(k)
  max(abs(f_prop_alive(a_M_burn[, , k]) - f_prop_alive(a_M_burn[, , k - 1]))))

## 04.3 Number of iterations reported in the manuscript: the first iteration at
## which the largest change falls below the tolerance (Section 4)
n_K_tol <- which(v_max_change < n_eps)[1]
## Check: once below the tolerance, the change stays below it up to K = 200
stopifnot(all(v_max_change[n_K_tol:n_burn] < n_eps))
#* Manuscript: a tolerance of 1e-10 was reached after 131 iterations; at K = 200
#* the largest change between successive iterations is numerically zero
n_K_tol
v_max_change[n_burn]

## 04.4 Secondary, not reported in the manuscript: analytic bound on K
#* After n_A - 1 iterations every age class below the open one consists only of
#* burn-in births; from then on the remaining deviation in the open class shrinks
#* by about rho per iteration, so K >= n_A - 1 + ln(eps) / ln(rho). The bound is
#* conservative: 156 iterations, vs. 131 needed in 04.3
n_Kmin <- (n_ages - 1) + ceiling(log(n_eps) / log(n_rho))
n_Kmin
## Largest change after K_min iterations (below the tolerance)
v_max_change[n_Kmin]

#******************************************************************************
# 05 Demographic validation ----------------------------------------------------
#******************************************************************************
## 05.1 Accounting: all states sum to initial population plus cumulative births
v_total_SoC <- apply(l_SoC$a_M, 3, sum)
v_expected  <- sum(m_init) + cumsum(c(0, v_newborns[-1]))
n_max_acc_diff <- max(abs(v_total_SoC - v_expected))
#* Manuscript: maximum absolute difference 1.2e-7
signif(n_max_acc_diff, 2)

## 05.2 Modeled living population vs. Census projections (millions)
v_pop_alive_SoC <- apply(l_SoC$a_M[, v_names_alive, ], 3, sum)
v_pop_alive_Trt <- apply(l_Trt$a_M[, v_names_alive, ], 3, sum)
v_pop_census    <- colSums(m_pop_census)
names(v_pop_alive_SoC) <- names(v_pop_alive_Trt) <- v_names_years
v_yrs_pop <- c("2050", "2100")
df_pop_check <- data.frame(
  Year       = v_yrs_pop,
  SoC_M      = round(v_pop_alive_SoC[v_yrs_pop] / 1e6, 1),
  Census_M   = round(v_pop_census[v_yrs_pop] / 1e6, 1),
  Gap_M      = round((v_pop_census[v_yrs_pop] - v_pop_alive_SoC[v_yrs_pop]) / 1e6, 1),
  Trt_gain_M = round((v_pop_alive_Trt[v_yrs_pop] - v_pop_alive_SoC[v_yrs_pop]) / 1e6, 2))
#* Manuscript: 325 vs. 361 million in 2050; 284 vs. 366 million in 2100
#* (82 million gap); treatment adds 4 million by 2100
df_pop_check

## 05.3 Excess deaths in 2023: model deaths vs. deaths implied by Census rates
#* Model deaths: everyone moving from a living state to D in the 2023 cycle
n_deaths_model  <- sum(l_SoC$a_TR[, v_names_alive, "D", 1])
#* Census-implied deaths: all-cause rates applied to the same living population
v_alive_2023    <- rowSums(m_init[, v_names_alive])
n_deaths_census <- sum(v_alive_2023 * (1 - exp(-m_r_death_all[, 1] * delta_t)))
n_ratio_deaths  <- n_deaths_model / n_deaths_census
#* Manuscript: 26% more deaths in 2023 than the Census inputs imply
round(n_ratio_deaths, 3)

## 05.4 Share of the population in the open oldest class (100+), Census data
v_share_open <- 100 * m_pop_census[n_ages, ] / colSums(m_pop_census)
#* Manuscript: 0.03% in 2023 and 0.29% in 2100
round(v_share_open[c("2023", "2100")], 2)

#******************************************************************************
# 06 Appendix E: reconciling state-specific and all-cause mortality ------------
#******************************************************************************
#* mu_H(a, c_t) = mu(a, c_t) / (pi_H + hr_S1 * pi_S1 + hr_S2 * pi_S2), where
#* pi_s are the shares of the living population aged a in state s at the
#* start of the cycle. mu_H is updated every cycle, including during burn-in.

## 06.1 Healthy-state death rate that reproduces the all-cause rate
f_mu_H_reconciled <- function(m_state, v_mu_all) {
  m_pi <- f_prop_alive(m_state)
  v_mu_all / (m_pi[, "H"] + hr_S1 * m_pi[, "S1"] + hr_S2 * m_pi[, "S2"])
}

## 06.2 One-year SoC transition array [from, to, age, 1] for a given mu_H
#* Same competing risks equations as in analysis/pSTM.R
f_make_P_one_year <- function(v_r_HS1, v_mu_H) {
  a_P <- array(0, dim = c(4, 4, n_ages, 1),
               dimnames = list(v_names_states, v_names_states, NULL, NULL))
  v_mu_S1 <- hr_S1 * v_mu_H
  v_mu_S2 <- hr_S2 * v_mu_H
  v_r_H_tot  <- v_r_HS1 + v_mu_H
  v_r_S1_tot <- r_S1H + r_S1S2 + v_mu_S1
  v_e_H  <- 1 - exp(-v_r_H_tot  * delta_t)
  v_e_S1 <- 1 - exp(-v_r_S1_tot * delta_t)
  a_P["H", "H",  , 1] <- exp(-v_r_H_tot * delta_t)
  a_P["H", "S1", , 1] <- v_r_HS1 / v_r_H_tot * v_e_H
  a_P["H", "D",  , 1] <- v_mu_H  / v_r_H_tot * v_e_H
  a_P["S1", "H",  , 1] <- r_S1H   / v_r_S1_tot * v_e_S1
  a_P["S1", "S1", , 1] <- exp(-v_r_S1_tot * delta_t)
  a_P["S1", "S2", , 1] <- r_S1S2  / v_r_S1_tot * v_e_S1
  a_P["S1", "D",  , 1] <- v_mu_S1 / v_r_S1_tot * v_e_S1
  a_P["S2", "S2", , 1] <- exp(-v_mu_S2 * delta_t)
  a_P["S2", "D",  , 1] <- 1 - exp(-v_mu_S2 * delta_t)
  a_P["D", "D", , 1] <- 1
  a_P
}

## 06.3 One cycle of the pSTM with mu_H updated from the current state shares
f_step_reconciled <- function(m_state, t_rates, n_births) {
  v_mu_H <- f_mu_H_reconciled(m_state, m_r_death_all[, t_rates])
  a_P_t  <- f_make_P_one_year(m_r_HS1[, t_rates], v_mu_H)
  f_run_pop_model(a_P_t, m_state, v_newborns = c(0, n_births),
                  v_birth_state = v_birth_state,
                  open_top = TRUE, track_transitions = FALSE)$a_M[, , 2]
}

## 06.4 Burn-in with 2023 rates, then combine proportions with 2023 Census counts
m_burn_rec <- cbind(H = m_pop_census[, 1], S1 = 0, S2 = 0, D = 0)
rownames(m_burn_rec) <- rownames(m_init)
for (k in 1:n_burn) {
  m_burn_rec <- f_step_reconciled(m_burn_rec, t_rates = 1, n_births = v_newborns[1])
}
m_init_rec <- cbind(m_pop_census[, 1] * f_prop_alive(m_burn_rec), D = 0)

## Check: the prevalence-weighted hazard equals the all-cause rate in 2023
v_mu_H_2023 <- f_mu_H_reconciled(m_init_rec, m_r_death_all[, 1])
m_pi_2023   <- f_prop_alive(m_init_rec)
stopifnot(isTRUE(all.equal(
  as.vector(v_mu_H_2023 * (m_pi_2023[, "H"] + hr_S1 * m_pi_2023[, "S1"] +
                           hr_S2 * m_pi_2023[, "S2"])),
  as.vector(m_r_death_all[, 1]))))

## 06.5 Project 2023-2100 under the SoC with reconciled mortality
v_pop_alive_rec <- numeric(n_cycles + 1)
names(v_pop_alive_rec) <- v_names_years
m_state <- m_init_rec
v_pop_alive_rec[1] <- sum(m_state[, v_names_alive])
for (t in 1:n_cycles) {
  m_state <- f_step_reconciled(m_state, t_rates = t, n_births = v_newborns[t + 1])
  v_pop_alive_rec[t + 1] <- sum(m_state[, v_names_alive])
}
#* Manuscript: reconciling mortality accounts for about 22 million of the 2100
#* gap with the Census projection
round((v_pop_alive_rec["2100"] - v_pop_alive_SoC["2100"]) / 1e6, 1)

## 07 Hexamap captions: largest SoC - Trt differences
m_prev_diff <- 100  * (l_out_SoC$m_prev_age - l_out_Trt$m_prev_age)
m_inc_diff  <- 1000 * (l_out_SoC$m_inc_age  - l_out_Trt$m_inc_age)
#* Manuscript: 3.8 pp at age 72 in 2100; 8.8 per 1,000 PY at 100+ in 2099
round(max(m_prev_diff[, "2100"]), 2); which.max(m_prev_diff[, "2100"]) - 1
round(m_inc_diff[n_ages, "2099"], 2)

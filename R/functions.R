### Main functions for the pSTM ###

## Transition probability array (competing risks)
#* Returns a_P[from, to, age, year]. Rows sum to 1 by construction.
f_create_transition_array <- function(m_r_HS1,
                                      m_r_death_H,
                                      r_S1H, r_S1S2,
                                      hr_S1, hr_S2,
                                      hr_S1S2_Trt = 1,
                                      n_t_cycle_length = 1){
  # Rate matrices must be age x year with the dimensions used to build a_P
  # (n_ages and n_years are set in analysis/pSTM.R); otherwise R recycles them silently
  stopifnot(isTRUE(all.equal(dim(m_r_HS1), c(n_ages, n_years))),
            isTRUE(all.equal(dim(m_r_death_H), dim(m_r_HS1))))

  # Initialize transition probability array
  a_P <- array(0,
               dim = c(n_states, n_states, n_ages, n_years),
               dimnames = list(v_names_states, v_names_states, 
                               v_names_ages, v_names_years))
  # Compute transition rates from S1 and S2 to death
  m_r_death_S1 <- m_r_death_H * hr_S1
  m_r_death_S2 <- m_r_death_H * hr_S2
  delta_t      <- n_t_cycle_length
  
  # From H: competing risks between onset and death
  m_r_H_tot          <- m_r_HS1 + m_r_death_H   # total rate of exiting H
  a_P["H", "H",  , ] <- exp(-m_r_H_tot * delta_t) # probability of staying in H
  a_P["H", "S1", , ] <- (m_r_HS1     / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
  a_P["H", "D",  , ] <- (m_r_death_H / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
  
  # From S1: competing risks between recovery, progression, and death
  r_S1S2_Trt <- r_S1S2 * hr_S1S2_Trt # progression rate S1 -> S2 under treatment
  m_r_S1_tot <- r_S1H + r_S1S2_Trt + m_r_death_S1 # total rate of exiting S1
  a_P["S1", "H",  , ] <- (r_S1H        / m_r_S1_tot) * (1 - exp(-m_r_S1_tot  * delta_t))
  a_P["S1", "S1", , ] <- exp(-m_r_S1_tot  * delta_t)  # probability of staying in S1
  a_P["S1", "S2", , ] <- (r_S1S2_Trt   / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
  a_P["S1", "D",  , ] <- (m_r_death_S1 / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
  
  # From S2: death is the only exit
  a_P["S2","S2", , ] <-     exp(-m_r_death_S2 * delta_t)  # probability of staying in S2
  a_P["S2","D",  , ] <- 1 - exp(-m_r_death_S2 * delta_t)  # probability of dying when in S2 
  
  # From D: absorbing state
  a_P["D","D", , ] <- 1

  # Eq. (4), second case: a state with no exits (r_tot = 0) gives 0/0 above
  a_P[is.nan(a_P)] <- 0

  return(list(
    a_P          = a_P,
    m_r_H_tot    = m_r_H_tot,
    m_r_S1_tot   = m_r_S1_tot,
    m_q_H        = m_r_death_H,
    m_r_death_S1 = m_r_death_S1,
    r_S1S2       = r_S1S2,
    r_S1S2_Trt   = r_S1S2_Trt
  ))
}

## Function to run matrix population STM
#### Population model: Equations (1) to (3) ####
f_run_pop_model <- function(a_P, m_init, v_newborns, 
                            v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0),
                            open_top = TRUE, track_transitions = TRUE) {
  n_ages    <- nrow(m_init)
  n_states  <- ncol(m_init)
  n_cycles  <- length(v_newborns) - 1
  n_P_years <- dim(a_P)[4] # 1 => time-invariant rates (used by the burn-in)
  # States must be in the same order in m_init, a_P and v_birth_state
  stopifnot(identical(colnames(m_init), dimnames(a_P)[[1]]),
            identical(names(v_birth_state), colnames(m_init)))

  # Population trace [age, state, year]
  a_M <- array(0, dim = c(n_ages, n_states, n_cycles + 1),
               dimnames = list(rownames(m_init), colnames(m_init), 
                               dimnames(a_P)[[4]][1:(n_cycles + 1)]))
  a_M[, , 1] <- m_init
  
  # Transition dynamics [age, from, to, cycle]; age and year at cycle start
  a_TR <- if (track_transitions) {
    array(0, dim = c(n_ages, n_states, n_states, n_cycles),
          dimnames = list(rownames(m_init), colnames(m_init),
                          colnames(m_init), dimnames(a_P)[[4]][1:n_cycles]))
  } else NULL
  for (t in 1:n_cycles) {
    t_P <- if (n_P_years == 1) 1 else t
    # Newborns enter the youngest age class in the birth state, Eq. (1)
    a_M[1, , t + 1] <- v_newborns[t + 1] * v_birth_state
    for (a in 1:n_ages) {
      v_from <- a_M[a, , t] # m(a, c_t)
      v_dest <- as.vector(v_from %*% a_P[, , a, t_P]) # m(a, c_t) P(a, c_t), Eq. (2)
      # Element [r, s] = m_r(a, c_t) * p_rs(a, c_t): number moving from r to s.
      # R recycles v_from down each column, so row r of P is scaled by v_from[r]
      if (track_transitions) a_TR[a, , , t] <- v_from * a_P[, , a, t_P]
      if (a < n_ages) { # Eq. (2); for age n_A - 2 this is also the first term of Eq. (3)
        a_M[a + 1, , t + 1]  <- a_M[a + 1, , t + 1] + v_dest
      } else if (open_top) { # open oldest class keeps its survivors, second term of Eq. (3)
        a_M[n_ages, , t + 1] <- a_M[n_ages, , t + 1] + v_dest
      } # closed: survivors leave
    }
  }
  return(list(a_M = a_M, a_TR = a_TR))
}

## Synthetic population arrays for period-specific survival and life expectancy
f_run_pop_model_synthetic <- function(a_P, v_newborns, 
                                      v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0)) {
  # Initialize synthetic population trace array for period-specific survival
  a_M_synthetic <- array(0,
                         dim = c(n_ages, n_states, n_years),
                         dimnames = list(v_names_ages, v_names_states, v_names_years))
  l_init <- 1
  a_M_synthetic[1, , ] <- l_init * v_birth_state

  # Initialize synthetic transition-count arrays
  a_TR_synthetic <- array(0,
                          dim = c(n_ages, n_states, n_states, n_years),
                          dimnames = list(v_names_ages, v_names_states,
                                          v_names_states, v_names_years))

  n_P_years <- dim(a_P)[4] # 1 => time-invariant rates
  # Simulation loop over all years
  for (year in 1:n_years) {
    # Index for transition probability array (may be time-varying)
    t_P <- if (n_P_years == 1) 1 else year
    
    # Simulation loop, for ages 1 to n_ages
    for (a in 1:n_ages) {
      
    # State vector at age a under fixed calendar year transition rates
    v_from_synthetic <- a_M_synthetic[a, , year]
    
    # Destination state vector
    v_dest_synthetic <- as.vector(v_from_synthetic %*% a_P[, , a, t_P])
    
    # Transition counts
    a_TR_synthetic[a, , , year] <- v_from_synthetic * a_P[, , a, t_P]
    
    # Advance age while holding calendar year fixed
    if (a < n_ages) {
      a_M_synthetic[a + 1, , year] <- v_dest_synthetic
    }
  }
  }
  
  # Return results in a list
  list(a_M_synthetic  = a_M_synthetic,
       a_TR_synthetic = a_TR_synthetic)
}

## Burn-in to obtain a model-consistent initial state matrix ----
#* Freeze the first-year transition probabilities and births, iterate to the
#* stationary age-specific health-state distribution, and apply that
#* distribution to the observed 2023 population counts by age.
f_burn_in <- function(a_P, v_pop_target, v_newborns_burn_in, n_burn = 200) {
  #* Transition probabilities of the first modeled year only
  a_P_1 <- a_P[, , , 1, drop = FALSE]
  #* Start from any distribution; the result does not depend on it
  m_init <- cbind(H = v_pop_target, S1 = 0, S2 = 0, D = 0)
  #* Iterate with calendar time frozen
  m_end <- f_run_pop_model(a_P_1, m_init, v_newborns = rep(v_newborns_burn_in, n_burn + 1),
                           v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0),
                           open_top = TRUE, track_transitions = FALSE)$a_M[, , n_burn + 1]
  #* Stationary age-specific proportions in each health state
  m_prop <- m_end[, v_names_alive] / rowSums(m_end[, v_names_alive])
  #* Combine with the observed age structure
  m_init <- cbind(H = v_pop_target  * m_prop[, "H"],
                  S1 = v_pop_target * m_prop[, "S1"],
                  S2 = v_pop_target * m_prop[, "S2"],
                  D = 0)
  return(m_init)
}

## Function to calculate exact person-years at risk under constant within-cycle transition rates
f_py_exact <- function(m_n, m_lambda, m_q, delta_t = 1) {
  #* expected time at risk per person (Eq. 12); with no exits (lambda = 0) everyone
  #* is at risk for the full cycle
  m_py_person <- ifelse(m_lambda > 0,
                        delta_t - (m_q / m_lambda) *
                          (delta_t - (1 - exp(-m_lambda * delta_t)) / m_lambda),
                        delta_t)
  m_n * m_py_person
}

## Epidemiological outcomes
# All outcomes indexed by age and year AT THE START of the cycle.
#* Rates for exact person-time at risk (Equation 12) are passed explicitly so that
#* each strategy uses its own total exit rates (lambda_r) and risk-set exit rates (q_r).
#* The risk set is R = {H, S1}: leaving it means H -> D, S1 -> S2, or S1 -> D.
f_outcomes <- function(l_pstm, n_ages, n_cycles, birth_year, period_year,
                       m_r_H_tot, m_r_S1_tot, m_q_H, m_q_S1,
                       n_t_cycle_length = 1,
                       v_states_dis = "S2", v_states_risk = c("H", "S1")) {
  #* birth cohort horizon H^B = min(a_max - a_0 - 1, c_max - c_b) (Section 5.5): a cohort
  #* entering in year c_b is observed for n_cycles - (c_b - c_0) cycles, and only up to
  #* age n_A - 2 because the open oldest class pools birth cohorts (Section 5.4.1)
  max_tau <- min(n_ages - 2, n_cycles - (birth_year - 1))
  tau <- 0:max_tau
  ages <- 0:(n_ages - 1)
  max_age <- n_ages - 1
  delta_t <- n_t_cycle_length
  a_M  <- l_pstm$a_M
  a_M_synthetic <- l_pstm$a_M_synthetic # synthetic population trace array for period-specific survival
  a_TR <- l_pstm$a_TR
  a_TR_synthetic <- l_pstm$a_TR_synthetic # synthetic transition-count array
  n_T  <- dim(a_TR)[4]
  
  m_alive <- apply(a_M[, v_names_alive, , drop = FALSE], c(1, 3), sum)
  m_dis   <- apply(a_M[, v_states_dis,  , drop = FALSE], c(1, 3), sum)
  
  m_prev_age <- m_dis / m_alive                     # age-specific
  v_prev_crude <- colSums(m_dis) / colSums(m_alive) # crude
  
  #* incident cases (Eq. 11): sum over at-risk origin states r in R (v_states_risk)
  #* and disease destination states s in Dis (v_states_dis)
  m_inc_n  <- apply(a_TR[, v_states_risk, v_states_dis, , drop = FALSE], c(1, 4), sum)
  #* exact expected person-time at risk under constant within-cycle rates (Eq. 12);
  #* one term per state in R = {H, S1}, so these lines must match v_states_risk
  m_py <- f_py_exact(a_M[, "H",  1:n_cycles], m_r_H_tot[, 1:n_cycles],
                     m_q_H[, 1:n_cycles], delta_t) +
    f_py_exact(a_M[, "S1", 1:n_cycles], m_r_S1_tot[, 1:n_cycles],
               m_q_S1[, 1:n_cycles], delta_t)
  m_inc_age    <- m_inc_n / m_py
  v_inc_crude  <- colSums(m_inc_n) / colSums(m_py)
  m_inc_age[!is.finite(m_inc_age)] <- NA
  
  m_deaths <- apply(a_TR[, v_names_alive, "D", , drop = FALSE], c(1, 4), sum)
  
  #* birth cohort-specific survival for cohort defined by specified birth year
  alive_init_birth <- sum(a_M[1, v_names_alive, birth_year])
  m_alive_tau_birth <- apply(a_M[1 + tau, v_names_alive, birth_year + tau, 
                                 drop = FALSE], c(1,3), sum)
  v_alive_tau_birth <- diag(m_alive_tau_birth)
  v_birth_surv <- v_alive_tau_birth / alive_init_birth
  
  #* period-specific survival using age-specific transition probabilities from
  #* specified calendar year (fixed; period_year)
  alive_init_period <- sum(a_M_synthetic[1, v_names_alive, period_year])
  v_alive_tau_period <- apply(a_M_synthetic[1 + ages, v_names_alive, period_year,
                                            drop = FALSE], 1, sum)
  v_period_surv <- v_alive_tau_period / alive_init_period
  
  #* retain state-specific life-table columns to calculate state-specific period survival
  m_alive_tau_period <- a_M_synthetic[1 + ages, v_names_alive, period_year]
  m_period_surv_state <- m_alive_tau_period / alive_init_period
  
  #* restricted life expectancy for birth cohort-specific and period-specific survival
  restr_le_birth <- delta_t*(sum(v_birth_surv) - 
                               0.5*(v_birth_surv[1] + v_birth_surv[1 + max_tau]))
  restr_le_period <- delta_t*(sum(v_period_surv) - 
                                0.5*(v_period_surv[1] + v_period_surv[1 + max_age]))
  
  #* state-specific restricted period life expectancy
  v_restr_le_period_state <- delta_t*(colSums(m_period_surv_state) -
                                        0.5*(m_period_surv_state[1, ] +
                                               m_period_surv_state[1 + max_age, ]))
  
  #* return results in a list
  return(list(m_prev_age = m_prev_age, 
              v_prev_crude = v_prev_crude,
              m_inc_age = m_inc_age,
              v_inc_crude = v_inc_crude,
              m_inc_n = m_inc_n,
              m_py = m_py,
              m_alive = m_alive, 
              m_dis = m_dis, 
              m_deaths = m_deaths,
              v_birth_surv = v_birth_surv,
              v_period_surv = v_period_surv,
              m_period_surv_state = m_period_surv_state,
              restr_le_birth = restr_le_birth,
              restr_le_period = restr_le_period,
              v_restr_le_period_state = v_restr_le_period_state))
}

## Direct age adjustment/standardization as a matrix product
# m_G is a (n_groups x n_ages) indicator matrix that collapses single years of
# age into the standard-population age groups: group counts = m_G %*% counts.
f_create_m_G <- function(df_std2000) {
  v_breaks <- c(-1, 0, 1, 4, 5, 8, 9, 11, 14, 17, 19, 24, 29, 34,
                39, 44, 49, 54, 59, 64, 69, 74, 79, 84, Inf)
  #* Labels are assigned to the age intervals by position, so the rows of
  #* std2000.csv must be in increasing age order (Under 1 year, 1 year, ..., 85+ years)
  v_grp <- cut(n_age_min:n_age_max, breaks = v_breaks,
               labels = df_std2000$age_group, right = TRUE)
  m_G <- outer(df_std2000$age_group, as.character(v_grp), "==") * 1
  dimnames(m_G) <- list(df_std2000$age_group, v_names_ages)
  return(m_G) 
}

f_age_adjust <- function(m_num, m_den, m_G, v_w) {
  m_rate_g <- (m_G %*% m_num) / (m_G %*% m_den)
  m_rate_g[!is.finite(m_rate_g)] <- NA
  #* Groups with no modeled ages (e.g., a model starting above age 0) have no rate;
  #* rescale the remaining weights so they sum to 1 in each year (Eq. 10)
  return(colSums(m_rate_g * v_w, na.rm = TRUE) / colSums(v_w * !is.na(m_rate_g)))
}

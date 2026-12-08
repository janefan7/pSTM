### Main functions for the pSTM ###

## Transition probability array (competing risks)
#* Returns a_P[from, to, age, year]. Rows sum to 1 by construction.
f_create_transition_array <- function(m_r_HS1,
                                      m_r_death_H,
                                      r_S1H, r_S1S2,
                                      hr_S1, hr_S2,
                                      hr_S1S2_Trt = 1,
                                      n_t_cycle_length = 1){
  
  # Initialize transition probability array
  a_P <- array(0,
               dim = c(n_states, n_states, n_ages, n_years),
               dimnames = list(v_names_states, v_names_states, 
                               v_names_ages, v_names_years))
  # Compute transition rates from S1 and S2 to death
  m_r_death_S1 <- m_r_death_H * hr_S1
  m_r_death_S2 <- m_r_death_H * hr_S2
  delta_t <- n_t_cycle_length
  
  # From H: competing risks between onset and death
  m_r_H_tot <- m_r_HS1 + m_r_death_H   # total rate of exiting H
  a_P["H", "H", , ]  <- exp(-m_r_H_tot * delta_t)
  a_P["H", "S1", , ] <- (m_r_HS1     / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
  a_P["H", "D", , ]  <- (m_r_death_H / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
  
  # From S1: competing risks between recovery, progression, and death
  r_S1S2_str <- r_S1S2 * hr_S1S2_Trt # progression rate S1 -> S2 under treatment
  m_r_S1_tot <- r_S1H + r_S1S2_str + m_r_death_S1 # total rate of exiting S1
  a_P["S1", "H", , ]  <- (r_S1H        / m_r_S1_tot) * (1 - exp(-m_r_S1_tot  * delta_t))
  a_P["S1", "S1", , ] <- exp(-m_r_S1_tot  * delta_t)
  a_P["S1", "S2", , ] <- (r_S1S2_str   / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
  a_P["S1", "D", , ]  <- (m_r_death_S1 / m_r_S1_tot) * (1 - exp(-m_r_S1_tot * delta_t))
  
  # From S2: death is the only exit
  a_P["S2","S2", , ] <- exp(-m_r_death_S2 * delta_t)
  a_P["S2","D", , ]  <- 1 - exp(-m_r_death_S2 * delta_t)
  
  # From D: absorbing state
  a_P["D","D", , ] <- 1
  
  return(a_P)
}

# Create transition arrays for Standard of Care (SoC) and treatment
# a_P_SoC <- f_create_transition_array(m_r_HS1,
#                                      m_r_death_H,
#                                      r_S1H, r_S1S2,
#                                      hr_S1, hr_S2,
#                                      hr_S1S2_Trt = 1)
# a_P_Trt <- f_create_transition_array(m_r_HS1,
#                                      m_r_death_H,
#                                      r_S1H, r_S1S2,
#                                      hr_S1, hr_S2,
#                                      hr_S1S2_Trt = hr_S1S2_Trt)

## Function to run matrix population STM
f_run_pop_model <- function(a_P,
                            m_init,
                            v_newborns,
                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0),
                            open_top          = TRUE,
                            track_transitions = TRUE){
  # Obtain number of states, ages, and years from the transition probability array
  n_states  <- dim(a_P)[1]
  n_ages    <- dim(a_P)[3]
  n_years  <- length(v_newborns)
  n_cycles <- n_years - 1
  n_P_years <- dim(a_P)[4]        # 1 => time-invariant rates
  # Obtain names of states, ages, and years from the transition probability array
  v_names_states <- dimnames(a_P)[[1]]
  v_names_ages <- dimnames(a_P)[[3]]
  v_names_years <- names(v_newborns)
  
  # Define number of cycles for later calculation of survival measures
  max_tau <- min(n_ages - 1, n_cycles)
  tau <- 0:max_tau
  
  # Population trace array: [age, state, year]
  a_M <- array(0, 
               dim = c(n_ages, n_states, n_years),
               dimnames = list(v_names_ages, v_names_states, v_names_years))
  
  # Store the initial state matrix in the first calendar year of the array
  a_M[, , 1] <- m_init
  
  # Transition-count array: [age, from, to, t]
  # Age and year are indexed at the START of the cycle, matching the
  # definition of N^inc(a, c_t) in the manuscript.
  a_TR <- NULL
  if (track_transitions) {
    a_TR <- array(0, dim = c(n_ages, n_states, n_states, n_cycles),
                  dimnames = list(v_names_ages, v_names_states,
                                  v_names_states, v_names_years[1:n_cycles]))
  }
  
  # Simulation loop over calendar-year cycles
  for (year in 1:n_cycles) { # year <- 1
    
    # Index for transition probability array (may be time-varying)
    t_P <- if (n_P_years == 1) 1 else year
    
    # Newborns enter the youngest age class in the birth state, Healthy in this example
    a_M[1, , year + 1]  <- v_newborns[year + 1] * v_birth_state
    
    # Simulation loop, for ages 1 to n_ages
    for (a in 1:(n_ages)) { # a <- 1
      
      # State vector of age class a at the start of the cycle
      v_from <- a_M[a, , year]
      
      # Destination state vector: m(a, c_t) %*% P(a, c_t), the manuscript's
      # aging equation written literally.
      v_dest <- as.vector(v_from %*% a_P[, , a, t_P])
      
      # Transition counts: element [r, s] is the number of individuals who move
      # from state r to state s. Multiplying the matrix by v_from scales row r
      # by m_r(a, c_t) (element-wise multiplication), because R recycles down the 
      # columns. Note that colSums() of this matrix equals v_dest.
      if (track_transitions) a_TR[a, , , year] <- v_from * a_P[, , a, t_P]
      
      # Survivors age one year. Individuals in the oldest class stay in it if
      # it is open-ended (e.g., "n_A - 1 and over"); otherwise, they leave the model.
      if (a < n_ages) {
        a_M[a + 1, , year + 1]  <- a_M[a + 1, , year + 1] + v_dest
      } else if (open_top) {
        a_M[n_ages, , year + 1] <- a_M[n_ages, , year + 1] + v_dest
      }
      
    }
  }
  
  # Return results in a list
  list(a_M  = a_M,
       a_TR = a_TR)
}

# Test running the population STM under SoC and treatment
# l_SoC <- f_run_pop_model(a_P_SoC,
#                            m_init,
#                            v_newborns,
#                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0),
#                            open_top          = TRUE,
#                            track_transitions = TRUE)
# l_Trt <- f_run_pop_model(a_P_Trt,
#                            m_init,
#                            v_newborns,
#                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0),
#                            open_top          = TRUE,
#                            track_transitions = TRUE)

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
  list(a_M_synthetic = a_M_synthetic,
       a_TR_synthetic = a_TR_synthetic)
}

# Test obtaining the synthetic population arrays under SoC and treatment
# l_synthetic_SoC <- f_run_pop_model_synthetic(a_P_SoC,
#                            v_newborns,
#                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0))
# l_synthetic_Trt <- f_run_pop_model_synthetic(a_P_Trt,
#                            v_newborns,
#                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0))

# l_SoC <- c(l_out_SoC, l_synthetic_SoC)
# l_Trt <- c(l_out_Trt, l_synthetic_Trt)

## Function to burn-in the model
# Freezes year-1 transition probabilities and a constant birth stream, runs the
# model to its stationary age x state structure, then rescales that structure to
# the observed year-1 age distribution. Unlike taking the profile from a later
# calendar year, this returns a state distribution that is consistent with the
# rates that will actually be applied in the first modeled year.
f_burn_in <- function(a_P, v_pop_target, v_newborns_burn_in, n_burn = 200) {
  a_P_1  <- a_P[, , , 1, drop = FALSE]
  m_init <- cbind(v_pop_target, 0, 0, 0)
  m_end  <- f_run_pop_model(a_P_1, m_init, v_newborns = rep(v_newborns_burn_in, n_burn + 1),
                            v_birth_state = c(H = 1, S1 = 0, S2 = 0, D = 0),
                            open_top = TRUE, track_transitions = FALSE)$a_M[, , n_burn + 1]
  m_prop <- m_end[, v_names_alive] / rowSums(m_end[, v_names_alive])
  m_out  <- cbind(H = v_pop_target * m_prop[, "H"],
                  S1 = v_pop_target * m_prop[, "S1"],
                  S2 = v_pop_target * m_prop[, "S2"],
                  D = 0)
  dimnames(m_out) <- list(v_names_ages, v_names_states)
  return(m_out)
}

## Epidemiological outcomes
# All outcomes indexed by age and year AT THE START of the cycle.
f_outcomes <- function(l_pstm, n_ages, n_cycles, birth_year, period_year, n_t_cycle_length = 1,
                       v_states_dis = "S2", v_states_risk = c("H", "S1"), s_from = "S1", s_to = "S2") {
  max_tau <- min(n_ages - 1, n_cycles) # max number of cycles for survival measures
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
  
  m_inc_n  <- a_TR[, s_from, s_to, ]                # incident cases
  m_risk_n <- apply(a_M[, v_states_risk, 1:n_T, drop = FALSE], c(1, 3), sum)
  #* person-time at risk: start-of-cycle count minus half of the exits
  m_exits  <- m_risk_n - apply(a_TR[, v_states_risk, v_states_risk, , drop = FALSE],
                               c(1, 4), sum)
  m_py     <- m_risk_n - 0.5 * m_exits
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
  v_grp <- cut(n_age_min:n_age_max, breaks = v_breaks,
               labels = df_std2000$age_group, right = TRUE)
  m_G <- outer(df_std2000$age_group, as.character(v_grp), "==") * 1
  dimnames(m_G) <- list(df_std2000$age_group, v_names_ages)
  return(m_G) 
}

f_age_adjust <- function(m_num, m_den, m_G, v_w) {
  m_rate_g <- (m_G %*% m_num) / (m_G %*% m_den)
  m_rate_g[!is.finite(m_rate_g)] <- NA
  return(colSums(m_rate_g * v_w, na.rm = TRUE))
}

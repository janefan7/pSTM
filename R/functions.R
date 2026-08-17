### Main functions for the pSTM ###

#### 04.1 Transition probability array (competing risks) -----------------------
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
  
  ## From H: competing risks between onset and death
  m_r_H_tot <- m_r_HS1 + m_r_death_H   # total rate of exiting H
  a_P["H", "H", , ]  <- exp(-m_r_H_tot)
  a_P["H", "S1", , ] <- (m_r_HS1     / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
  a_P["H", "D", , ]  <- (m_r_death_H / m_r_H_tot) * (1 - exp(-m_r_H_tot * delta_t))
  
  # From S1: competing risks between recovery, progression and death
  r_S1S2_str <- r_S1S2 * hr_S1S2_Trt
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
  n_cycles  <- length(v_newborns)
  n_years   <- n_cycles - 1
  n_P_years <- dim(a_P)[4]        # 1 => time-invariant rates
  # Obtain names of states, ages, and years from the transition probability array
  v_names_states <- dimnames(a_P)[[1]]
  v_names_ages <- dimnames(a_P)[[3]]
  v_names_years <- names(v_newborns)
  
  ## Population trace array: [age, state, year]
  a_M <- array(0, 
               dim = c(n_ages, n_states, n_cycles),
               dimnames = list(v_names_ages, v_names_states, v_names_years))
  
  # Store the initial state matrix in the first row of the array
  a_M[, , 1] <- m_init
  
  ## Transition-count array: [age, from, to, cycle]
  # Age and year are indexed at the START of the cycle, matching the
  # definition of N^inc(a, c_t) in the manuscript.
  a_TR <- NULL
  if (track_transitions) {
    a_TR <- array(0, dim = c(n_ages, n_states, n_states, n_cycles),
                  dimnames = list(v_names_ages, v_names_states,
                                  v_names_states, v_names_years))
  }
  
  # Simulation loop over calendar years
  for (year in 1:n_years) { # year <- 1
    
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
      # by m_r(a, c_t), because R recycles down the columns. Note that
      # colSums() of this matrix equals v_dest.
      if (track_transitions) a_TR[a, , , year] <- v_from * a_P[, , a, t_P]
      
      # Survivors age one year. Individuals in the oldest class stay in it if
      # it is open-ended ("n_A - 1 and over"); otherwise they leave the model.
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
# res_SoC <- f_run_pop_model(a_P_SoC,
#                            m_init,
#                            v_newborns,
#                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0),
#                            open_top          = TRUE,
#                            track_transitions = TRUE)
# res_Trt <- f_run_pop_model(a_P_Trt,
#                            m_init,
#                            v_newborns,
#                            v_birth_state     = c(H = 1, S1 = 0, S2 = 0, D = 0),
#                            open_top          = TRUE,
#                            track_transitions = TRUE)

## Function to burn-in the model
# Freezes year-1 transition probabilities and a constant birth stream, runs the
# model to its stationary age x state structure, then rescales that structure to
# the observed year-1 age distribution. Unlike taking the profile from a later
# calendar year, this returns a state distribution that is consistent with the
# rates that will actually be applied in the first modelled year.
f_burn_in <- function(a_P, v_pop_target, v_newborns_burn_in, n_burn = 200) {
  a_P_1  <- a_P[, , , 1, drop = FALSE]
  m_init <- cbind(v_pop_target, 0, 0, 0)
  m_end  <- f_run_pop_model(a_P_1, m_init, rep(v_newborns_burn_in, n_burn + 1),
                       track = FALSE)$a_M[, , n_burn + 1]
  m_prop <- m_end[, v_names_alive] / rowSums(m_end[, v_names_alive])
  m_out  <- cbind(v_pop_target * m_prop[, "H"],
                  v_pop_target * m_prop[, "S1"],
                  v_pop_target * m_prop[, "S2"],
                  0)
  dimnames(m_out) <- list(v_names_ages, v_names_states)
  return(m_out)
}

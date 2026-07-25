### Main functions for the pSTM ###

## Function to create transition probability array using competing risks
create_transition_array <- function(hr_S1S2 = 1){
  
  # Initialize transition probability array
  a_P <- array(0,
               dim = c(n_states, n_states, n_ages, n_years),
               dimnames = list(v_names_states, v_names_states, v_names_ages,
                               v_names_years))
  # From H
  m_tot_rate_H <- m_r_HS1 + m_r_death_H   # total rate of exiting H
  a_P["H","H",,]  <- exp(-m_tot_rate_H)
  a_P["H","S1",,] <- (m_r_HS1 / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
  a_P["H","D",,]  <- (m_r_death_H / m_tot_rate_H) * (1 - exp(-m_tot_rate_H))
  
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

## Function to run matrix population STM
run_pop_model <- function(a_P){
  
  # Initialize population array
  a_M <- array(0, 
               dim = c(n_ages, n_states, n_years),
               dimnames = list(v_names_ages, v_names_states, v_names_years))
  
  #* Store the initial state matrix in the first row of the array
  a_M[, , 1] <- m_init
  
  # Initialize matrix for number of incident cases of S2
  m_new_S2 <- matrix(0, nrow = n_ages, ncol = n_years,
                     dimnames = list(v_names_ages, v_names_years))
  
  # Initialize matrix for number of individuals at risk for S2
  m_at_risk <- matrix(0, nrow = n_ages, ncol = n_years,
                      dimnames = list(v_names_ages, v_names_years))
  
  # Simulation loop, for years 2 to n_years (year+1)
  for (year in 1:(n_years - 1)){ # year <- 1
    
    # Update influx into population at 1st age (age 0), newborns enter Healthy
    a_M[1, "H", year + 1] <- v_newborns[year + 1] 
    a_M[1, "S1", year + 1] <- 0
    a_M[1, "S2", year + 1] <- 0
    a_M[1, "D", year + 1] <- 0
    
    # Simulation loop, for ages 1 to n_ages
    for (a in 1:(n_ages - 1)){ # a <- 1
      
      # Obtain population trace array
      a_M[a + 1, , year + 1] <- a_M[a, , year] %*% a_P[, , a, year]
      
      # Obtain matrix of incident S2 cases by age and year
      m_new_S2[a, year + 1] <- a_M[a, "S1", year] %*% a_P["S1", "S2", a, year]
      
      # Obtain matrix of population at risk for S2 by age and year
      m_at_risk[a, year + 1] <- a_M[a, "H", year] + a_M[a, "S1", year]
    }
  }
  
  # Compute crude incidence
  crude_inc_S2 <- colSums(m_new_S2) / colSums(m_at_risk)
  
  # Compute age-specific incidence
  m_age_inc_S2 <- m_new_S2 / m_at_risk
  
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

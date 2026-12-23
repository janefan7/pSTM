################################################################################
######  Comparison of initial state matrices: burn-in vs. linear-with-age  #####
################################################################################

#* This script reproduces the initialization comparison reported in the
#* Results (crude prevalence paragraph) and Appendix Figure F.2 of the
#* manuscript. It compares the burn-in initial state matrix with two
#* alternative starts that use the same 2023 Census age structure:
#*   1. Linear with age: the proportions Sick (S1) and Sicker (S2) rise
#*      linearly from 0 at age 0 to 64% and 16% at age 100+.
#*   2. Linear with age, rescaled: the same shape, scaled so that the 2023
#*      shares of S1 and S2 equal those of the burn-in, so that only the age
#*      pattern differs from the burn-in start.
#*
#* Run analysis/pSTM.R (sections 01 to 05) first; this script uses its objects.

#******************************************************************************
# 01 Check required objects ----------------------------------------------------
#******************************************************************************
v_required <- c("a_P_SoC", "m_init", "m_pop_census", "v_newborns", "v_birth_state",
                "n_age_min", "n_age_max", "n_years", "v_names_years",
                "v_names_alive", "l_SoC", "f_run_pop_model")

stopifnot("Run analysis/pSTM.R first" = all(sapply(v_required, exists)))

#******************************************************************************
# 02 Helper functions ----------------------------------------------------------
#******************************************************************************
## Crude prevalence of the Sicker state (S2) by year from a population trace
f_crude_prev <- function(a_M) {
  apply(a_M, 3, function(m) sum(m[, "S2"]) / sum(m[, v_names_alive]))
}

## Summary of an alternative start relative to the burn-in projection
#* year_first_above_tol: first year in which the absolute gap exceeds `tol`
#* year_within_tol: first year from which the absolute gap stays below `tol`
#* (0.001 = 0.1 percentage points) for the rest of the projection
f_init_summary <- function(v_prev, v_prev_ref, v_years, tol = 0.001) {
  v_gap <- abs(v_prev - v_prev_ref)
  v_ok  <- rev(cumprod(rev(v_gap < tol))) == 1
  data.frame(prev_2023_pct        = 100 * v_prev[1],
             min_prev_pct         = 100 * min(v_prev),
             year_min             = v_years[which.min(v_prev)],
             max_gap_pp           = 100 * max(v_gap),
             year_max_gap         = v_years[which.max(v_gap)],
             year_first_above_tol = if (any(v_gap > tol)) v_years[which(v_gap > tol)[1]] else NA,
             year_within_tol      = if (any(v_ok)) v_years[which(v_ok)[1]] else NA)
}

#******************************************************************************
# 03 Alternative initial state matrices ---------------------------------------
#******************************************************************************
v_age <- n_age_min:n_age_max                             # vector of age 
v_N   <- m_pop_census[, 1]                               # 2023 Census counts by age
v_lin <- (v_age - n_age_min) / (n_age_max - n_age_min)   # 0 at age 0, 1 at age 100+

## 1. Linear with age: S1 and S2 reach 64% and 16% at age 100+
p_S1_max <- 0.64
p_S2_max <- 0.16
m_init_lin <- cbind(H  = v_N * (1 - (p_S1_max + p_S2_max) * v_lin),
                    S1 = v_N * p_S1_max * v_lin,
                    S2 = v_N * p_S2_max * v_lin,
                    D  = 0)

## 2. Same shape, rescaled to the burn-in's 2023 shares of S1 and S2
share_S1 <- sum(m_init[, "S1"]) / sum(m_init[, v_names_alive])
share_S2 <- sum(m_init[, "S2"]) / sum(m_init[, v_names_alive])
k_scale  <- sum(v_N) / sum(v_N * v_lin)
m_init_lin_scaled <- cbind(H  = v_N * (1 - k_scale * (share_S1 + share_S2) * v_lin),
                           S1 = v_N * k_scale * share_S1 * v_lin,
                           S2 = v_N * k_scale * share_S2 * v_lin,
                           D  = 0)

## Checks: valid proportions, same age structure as the burn-in start, and
## (rescaled start only) the same 2023 S1 and S2 shares as the burn-in
stopifnot(all(m_init_lin[, "H"] >= 0), all(m_init_lin_scaled[, "H"] >= 0))
stopifnot(isTRUE(all.equal(unname(rowSums(m_init_lin)),        unname(rowSums(m_init)))),
          isTRUE(all.equal(unname(rowSums(m_init_lin_scaled)), unname(rowSums(m_init)))))
stopifnot(isTRUE(all.equal(sum(m_init_lin_scaled[, "S2"]) / sum(m_init_lin_scaled[, v_names_alive]),
                           share_S2)))

#******************************************************************************
# 04 Project the standard of care from each start ------------------------------
#******************************************************************************
a_M_lin        <- f_run_pop_model(a_P_SoC, m_init_lin, v_newborns, v_birth_state,
                           open_top = TRUE, track_transitions = FALSE)$a_M

a_M_lin_scaled <- f_run_pop_model(a_P_SoC, m_init_lin_scaled, v_newborns, v_birth_state,
                                  open_top = TRUE, track_transitions = FALSE)$a_M

v_prev_burn       <- f_crude_prev(l_SoC$a_M)
v_prev_lin        <- f_crude_prev(a_M_lin)
v_prev_lin_scaled <- f_crude_prev(a_M_lin_scaled)
v_years           <- as.numeric(v_names_years)

#******************************************************************************
# 05 Numbers reported in the manuscript ----------------------------------------
#******************************************************************************
df_init_summary <- rbind(
  "Linear with age"           = f_init_summary(v_prev_lin,        v_prev_burn, v_years),
  "Linear with age, rescaled" = f_init_summary(v_prev_lin_scaled, v_prev_burn, v_years))
print(round(df_init_summary, 2))

#******************************************************************************
# 06 Appendix Figure F.2 ---------------------------------------------------------
#******************************************************************************
library(ggplot2)
df_init_plot <- data.frame(
  Year           = rep(v_years, times = 3),
  Prevalence     = 100 * c(v_prev_burn, v_prev_lin, v_prev_lin_scaled),
  Initialization = factor(rep(c("Burn-in", "Linear with age",
                                "Linear with age, rescaled"), each = n_years),
                          levels = c("Burn-in", "Linear with age",
                                     "Linear with age, rescaled")))

gg_initialization <- ggplot(df_init_plot, aes(x = Year, y = Prevalence,
                         color = Initialization, linetype = Initialization)) +
  geom_line(linewidth = 1) +
  labs(x = "Calendar year", y = "Crude prevalence (%)",
       color = "Initialization", linetype = "Initialization") +
  ylim(0, NA) +
  theme_minimal() +
  theme(text = element_text(size = 14),
        legend.position = "inside", legend.position.inside = c(0.95, 0.95),
        legend.justification = c("right", "top"),
        legend.key.width = unit(1, "cm"),
        legend.background = element_blank(),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.title.y = element_text(margin = margin(r = 10)))
gg_initialization
ggsave("figs/initialization.png", gg_initialization, width = 6.5, height = 5, dpi = 300)
             

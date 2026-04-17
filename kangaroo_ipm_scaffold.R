##############################################################################
# Integrated Population Model for Kangaroos — Western NSW
#
# Scaffold based on Schaub & Kery (2021) IPM framework
# Key sources: Ch 4 (state-space), Ch 5 (basic IPM), Ch 7/8 (covariates),
#              Ch 17 (harvest), Ch 19 (large-scale surveys)
#
# Data requirements:
#   - Aerial survey population estimates and their SEs
#   - Harvest records (numbers taken per year)
#   - Rainfall or other environmental covariates
##############################################################################

library(jagsUI)

# ============================================================================
# SECTION 1: JAGS MODEL
# ============================================================================

jags_model <- "model {

  # --------------------------------------------------------------------------
  # 1. PRIORS
  # --------------------------------------------------------------------------

  # -- Initial population sizes --
  N_juv[1] ~ dnorm(N_juv_init, 1 / (N_juv_init * 0.2)^2) T(0,)
  N_adult[1] ~ dnorm(N_adult_init, 1 / (N_adult_init * 0.2)^2) T(0,)

  # -- Natural survival intercepts (logit scale) --
  alpha_sa ~ dnorm(0, 0.1)    # adult survival intercept
  alpha_sj ~ dnorm(0, 0.1)    # juvenile survival intercept

  # -- Fecundity intercept (log scale) --
  # Fecundity = female young per adult female per year
  alpha_f ~ dnorm(0, 0.1)

  # -- Rainfall effects on vital rates --
  beta_rain_sa ~ dnorm(0, 1)   # rainfall -> adult survival
  beta_rain_sj ~ dnorm(0, 1)   # rainfall -> juvenile survival
  beta_rain_f  ~ dnorm(0, 1)   # rainfall -> fecundity

  # -- Density-dependence effects --
  beta_dd_sj ~ dnorm(0, 1)     # density -> juvenile survival
  beta_dd_f  ~ dnorm(0, 1)     # density -> fecundity

  # -- Process variance (temporal random effects) --
  sigma_sa ~ dunif(0, 3)
  sigma_sj ~ dunif(0, 3)
  sigma_f  ~ dunif(0, 3)
  tau_sa <- 1 / sigma_sa^2
  tau_sj <- 1 / sigma_sj^2
  tau_f  <- 1 / sigma_f^2

  # -- Observation model variance (additional overdispersion beyond known SEs) --
  sigma_obs ~ dunif(0, 5)
  tau_obs_extra <- 1 / sigma_obs^2

  # --------------------------------------------------------------------------
  # 2. PROCESS MODEL — Age-structured population dynamics
  # --------------------------------------------------------------------------

  for (t in 1:(T - 1)) {

    # -- Temporal random effects --
    epsilon_sa[t] ~ dnorm(0, tau_sa)
    epsilon_sj[t] ~ dnorm(0, tau_sj)
    epsilon_f[t]  ~ dnorm(0, tau_f)

    # -- Standardised density for density-dependence --
    dens[t] <- N_total[t] / K

    # -- Natural vital rates (before harvest) --
    logit(surv_adult[t]) <- alpha_sa
                            + beta_rain_sa * rain_std[t]
                            + epsilon_sa[t]

    logit(surv_juv[t])   <- alpha_sj
                            + beta_rain_sj * rain_std[t]
                            + beta_dd_sj * dens[t]
                            + epsilon_sj[t]

    log(fecundity[t])    <- alpha_f
                            + beta_rain_f * rain_std[t]
                            + beta_dd_f * dens[t]
                            + epsilon_f[t]

    # -- Harvest mortality --
    # Harvest rate = harvested / pre-harvest population
    # Assume harvest is non-selective (proportional across age classes)
    harvest_rate[t] <- H[t] / max(N_total[t], 1)

    # -- Population dynamics --
    # Juveniles produced this year (post-breeding census)
    N_juv[t + 1] <- N_adult[t] * fecundity[t]

    # Adults surviving to next year = (juveniles maturing + adults surviving)
    #                                  minus harvest
    survivors[t] <- N_juv[t] * surv_juv[t] + N_adult[t] * surv_adult[t]
    N_adult[t + 1] <- survivors[t] * (1 - harvest_rate[t])

    # Total population
    N_total[t + 1] <- N_juv[t + 1] + N_adult[t + 1]
  }

  # Total population in year 1
  N_total[1] <- N_juv[1] + N_adult[1]

  # Terminal year random effects (needed for derived quantities)
  epsilon_sa[T] ~ dnorm(0, tau_sa)
  epsilon_sj[T] ~ dnorm(0, tau_sj)
  epsilon_f[T]  ~ dnorm(0, tau_f)

  # --------------------------------------------------------------------------
  # 3. OBSERVATION MODEL — Aerial survey counts
  # --------------------------------------------------------------------------

  for (t in 1:T) {
    # Survey estimate with known SE plus additional overdispersion
    tau_total[t] <- 1 / (var_survey[t] + sigma_obs^2)
    C[t] ~ dnorm(N_total[t], tau_total[t])
  }

  # --------------------------------------------------------------------------
  # 4. HARVEST DATA LIKELIHOOD
  # --------------------------------------------------------------------------

  for (t in 1:(T - 1)) {
    # Observed harvest assumed known with small error
    # (harvest records are administrative, not estimated)
    H_obs[t] ~ dpois(H[t] + 0.001)
  }

  # --------------------------------------------------------------------------
  # 5. DERIVED QUANTITIES
  # --------------------------------------------------------------------------

  for (t in 1:(T - 1)) {
    lambda[t] <- N_total[t + 1] / max(N_total[t], 1)
  }

  # Mean vital rates across all years
  mean_surv_adult <- mean(surv_adult[1:(T-1)])
  mean_surv_juv   <- mean(surv_juv[1:(T-1)])
  mean_fecundity  <- mean(fecundity[1:(T-1)])
  mean_lambda     <- mean(lambda[1:(T-1)])
}
"

# ============================================================================
# SECTION 2: DATA PREPARATION
# ============================================================================

prepare_data <- function(survey_estimates,
                         survey_ses,
                         harvest_numbers,
                         rainfall,
                         K_estimate = NULL) {
  # survey_estimates : vector of aerial survey population estimates (length T)
  # survey_ses       : vector of standard errors for each survey (length T)
  # harvest_numbers  : vector of annual harvest numbers (length T-1)
  # rainfall         : vector of annual rainfall values (length T)
  # K_estimate       : carrying capacity estimate (scalar); if NULL, use max observed

  T <- length(survey_estimates)

  if (is.null(K_estimate)) {
    K_estimate <- max(survey_estimates, na.rm = TRUE) * 1.5
  }

  rain_std <- (rainfall - mean(rainfall, na.rm = TRUE)) / sd(rainfall, na.rm = TRUE)

  jags_data <- list(
    C           = survey_estimates,
    var_survey  = survey_ses^2,
    H_obs       = harvest_numbers,
    H           = harvest_numbers,
    rain_std    = rain_std,
    T           = T,
    K           = K_estimate,
    N_juv_init  = survey_estimates[1] * 0.3,
    N_adult_init = survey_estimates[1] * 0.7
  )

  return(jags_data)
}

# ============================================================================
# SECTION 3: MODEL FITTING
# ============================================================================

fit_kangaroo_ipm <- function(jags_data,
                             n_chains = 3,
                             n_adapt = 5000,
                             n_burnin = 20000,
                             n_iter = 50000,
                             n_thin = 10) {

  model_file <- tempfile(fileext = ".jags")
  writeLines(jags_model, model_file)

  inits <- function() {
    list(
      alpha_sa   = rnorm(1, 1.5, 0.3),
      alpha_sj   = rnorm(1, 0.5, 0.3),
      alpha_f    = rnorm(1, -0.5, 0.3),
      sigma_sa   = runif(1, 0.1, 0.5),
      sigma_sj   = runif(1, 0.1, 0.5),
      sigma_f    = runif(1, 0.1, 0.5),
      sigma_obs  = runif(1, 0.1, 1.0)
    )
  }

  params <- c(
    "N_total", "N_juv", "N_adult",
    "surv_adult", "surv_juv", "fecundity",
    "lambda", "harvest_rate",
    "alpha_sa", "alpha_sj", "alpha_f",
    "beta_rain_sa", "beta_rain_sj", "beta_rain_f",
    "beta_dd_sj", "beta_dd_f",
    "sigma_sa", "sigma_sj", "sigma_f", "sigma_obs",
    "mean_surv_adult", "mean_surv_juv", "mean_fecundity", "mean_lambda"
  )

  out <- jags(
    data      = jags_data,
    inits     = inits,
    parameters.to.save = params,
    model.file = model_file,
    n.chains  = n_chains,
    n.adapt   = n_adapt,
    n.burnin  = n_burnin,
    n.iter    = n_iter + n_burnin,
    n.thin    = n_thin,
    parallel  = TRUE
  )

  return(out)
}

# ============================================================================
# SECTION 4: SIMULATED DATA FOR TESTING
# ============================================================================

simulate_kangaroo_data <- function(T = 20, seed = 42) {
  set.seed(seed)

  true_sa <- 0.85
  true_sj <- 0.50
  true_f  <- 0.6
  K <- 100000

  rainfall <- rnorm(T, mean = 350, sd = 120)
  rain_std <- (rainfall - mean(rainfall)) / sd(rainfall)

  N_juv   <- numeric(T)
  N_adult <- numeric(T)
  H       <- numeric(T - 1)

  N_adult[1] <- 60000
  N_juv[1]   <- 20000

  for (t in 1:(T - 1)) {
    dens <- (N_juv[t] + N_adult[t]) / K

    sa_t <- plogis(qlogis(true_sa) + 0.3 * rain_std[t] + rnorm(1, 0, 0.15))
    sj_t <- plogis(qlogis(true_sj) + 0.5 * rain_std[t] - 0.5 * dens + rnorm(1, 0, 0.2))
    f_t  <- exp(log(true_f) + 0.4 * rain_std[t] - 0.3 * dens + rnorm(1, 0, 0.15))

    N_total_t <- N_juv[t] + N_adult[t]
    H[t] <- rbinom(1, size = round(N_total_t), prob = 0.10)

    survivors <- N_juv[t] * sj_t + N_adult[t] * sa_t
    N_adult[t + 1] <- max(1, survivors * (1 - H[t] / max(N_total_t, 1)))
    N_juv[t + 1]   <- max(1, N_adult[t] * f_t)
  }

  N_total <- N_juv + N_adult

  survey_cv <- runif(T, 0.10, 0.25)
  survey_se <- N_total * survey_cv
  survey_est <- rnorm(T, N_total, survey_se)
  survey_est <- pmax(survey_est, 100)

  list(
    survey_estimates = round(survey_est),
    survey_ses       = round(survey_se),
    harvest_numbers  = H,
    rainfall         = rainfall,
    true_N_total     = N_total,
    true_N_juv       = N_juv,
    true_N_adult     = N_adult
  )
}

# ============================================================================
# SECTION 5: PLOTTING AND DIAGNOSTICS
# ============================================================================

plot_ipm_results <- function(out, sim_data = NULL) {
  T <- out$mcmc.info$n.samples

  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

  # Panel 1: Population trajectory
  N_med <- out$q50$N_total
  N_lo  <- out$q2.5$N_total
  N_hi  <- out$q97.5$N_total
  T_len <- length(N_med)
  years <- 1:T_len

  plot(years, N_med, type = "l", lwd = 2, col = "darkblue",
       ylim = range(c(N_lo, N_hi), na.rm = TRUE),
       xlab = "Year", ylab = "Population size",
       main = "Population trajectory")
  polygon(c(years, rev(years)), c(N_lo, rev(N_hi)),
          col = rgb(0, 0, 0.8, 0.2), border = NA)
  if (!is.null(sim_data)) {
    points(years, sim_data$survey_estimates[1:T_len], pch = 16, col = "red", cex = 0.8)
    lines(years, sim_data$true_N_total[1:T_len], col = "darkgreen", lwd = 2, lty = 2)
    legend("topright", c("Estimated", "True", "Survey"),
           col = c("darkblue", "darkgreen", "red"),
           lty = c(1, 2, NA), pch = c(NA, NA, 16), cex = 0.7)
  }

  # Panel 2: Adult survival
  sa_med <- out$q50$surv_adult
  sa_lo  <- out$q2.5$surv_adult
  sa_hi  <- out$q97.5$surv_adult
  T_vr <- length(sa_med)
  plot(1:T_vr, sa_med, type = "l", lwd = 2, col = "darkred",
       ylim = c(0, 1), xlab = "Year", ylab = "Survival probability",
       main = "Adult survival")
  polygon(c(1:T_vr, T_vr:1), c(sa_lo, rev(sa_hi)),
          col = rgb(0.8, 0, 0, 0.2), border = NA)

  # Panel 3: Juvenile survival
  sj_med <- out$q50$surv_juv
  sj_lo  <- out$q2.5$surv_juv
  sj_hi  <- out$q97.5$surv_juv
  plot(1:T_vr, sj_med, type = "l", lwd = 2, col = "darkorange",
       ylim = c(0, 1), xlab = "Year", ylab = "Survival probability",
       main = "Juvenile survival")
  polygon(c(1:T_vr, T_vr:1), c(sj_lo, rev(sj_hi)),
          col = rgb(0.8, 0.5, 0, 0.2), border = NA)

  # Panel 4: Lambda (population growth rate)
  lam_med <- out$q50$lambda
  lam_lo  <- out$q2.5$lambda
  lam_hi  <- out$q97.5$lambda
  T_lam <- length(lam_med)
  plot(1:T_lam, lam_med, type = "l", lwd = 2, col = "darkgreen",
       ylim = range(c(lam_lo, lam_hi, 1), na.rm = TRUE),
       xlab = "Year", ylab = "Lambda",
       main = "Population growth rate")
  polygon(c(1:T_lam, T_lam:1), c(lam_lo, rev(lam_hi)),
          col = rgb(0, 0.6, 0, 0.2), border = NA)
  abline(h = 1, lty = 2, col = "grey50")
}

# ============================================================================
# SECTION 6: EXAMPLE USAGE
# ============================================================================

run_example <- function() {
  cat("Simulating kangaroo population data...\n")
  sim <- simulate_kangaroo_data(T = 20)

  cat("Preparing JAGS data...\n")
  jdat <- prepare_data(
    survey_estimates = sim$survey_estimates,
    survey_ses       = sim$survey_ses,
    harvest_numbers  = sim$harvest_numbers,
    rainfall         = sim$rainfall,
    K_estimate       = 120000
  )

  cat("Fitting IPM (this will take several minutes)...\n")
  out <- fit_kangaroo_ipm(
    jags_data = jdat,
    n_chains  = 3,
    n_burnin  = 5000,
    n_iter    = 10000,
    n_thin    = 5
  )

  cat("\n=== MODEL SUMMARY ===\n")
  print(out$summary[c("mean_surv_adult", "mean_surv_juv",
                       "mean_fecundity", "mean_lambda",
                       "alpha_sa", "alpha_sj", "alpha_f",
                       "beta_rain_sa", "beta_rain_sj", "beta_rain_f",
                       "beta_dd_sj", "beta_dd_f",
                       "sigma_sa", "sigma_sj", "sigma_f", "sigma_obs"),
                     c("mean", "sd", "2.5%", "50%", "97.5%", "Rhat", "n.eff")])

  cat("\nPlotting results...\n")
  plot_ipm_results(out, sim)

  return(list(model = out, sim_data = sim))
}

# Uncomment to run:
# results <- run_example()

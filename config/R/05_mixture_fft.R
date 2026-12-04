# ==============================================================================
# R/05_mixture_fft.R
# Exponentially Tilted Mixture Complex FFT & Exact Analytical Sensitivities
# ==============================================================================

library(statmod)

# 1. Gauss-Hermite Quadrature for Systemic Factor Theta_t
get_gh_quadrature <- function(Q, log_mean, log_var) {
  gh <- gauss.quad.prob(Q, dist = "normal", mu = log_mean, sigma = sqrt(log_var))
  list(theta_nodes = exp(gh$nodes), weights = gh$weights)
}

# 2. Retention Probability & Derivative wrt Relative Price Change (Eq. 44)
eval_retention <- function(delta_pi, beta_0, beta_1, beta_2, kappa_t) {
  shock_excess <- pmax(0, delta_pi - kappa_t)
  logit_val <- -beta_0 + beta_1 * delta_pi + beta_2 * (shock_excess^2)
  p <- 1 / (1 + exp(logit_val))
  dp_ddelta <- -p * (1 - p) * (beta_1 + 2 * beta_2 * shock_excess)
  list(p = p, dp_ddelta = dp_ddelta)
}

# 3. Tilted Inverse FFT Synthesis & Exact Grid Sensitivities (Eqs. 15 & 39)
compute_mixture_fft_and_grad <- function(profiles, theta, theta_prev, phi_mat, params) {
  K <- params$K_fft
  dx <- params$dx_fft
  eta <- params$eta_fft
  S_max <- K * dx

  # Frequency grid omega_r (with exponential tilting i * eta)
  freq_idx <- c(0:(K/2 - 1), (-K/2):-1)
  omega <- (2 * pi * freq_idx) / S_max
  s_tilt <- -1i * omega + eta  # Laplace argument s = eta - i * omega

  # Log-linear tariff update & retention probabilities per profile j = 1..P
  log_ratio <- as.vector(phi_mat %*% (theta - theta_prev))
  delta_pi <- exp(log_ratio) - 1
  ret <- eval_retention(delta_pi, params$beta_0, params$beta_1, params$beta_2, params$kappa_t)
  p_j <- ret$p
  # d(p_j)/d(theta_k) = dp/ddelta * (1 + delta_pi) * phi_{j,k}
  dp_dtheta <- sweep(phi_mat, 1, ret$dp_ddelta * (1 + delta_pi), "*")

  gh <- get_gh_quadrature(params$Q_gh, params$theta_log_mean, params$theta_log_var)
  x_grid <- (0:(K - 1)) * dx
  tilt_factor <- exp(eta * x_grid) / dx

  f_mix <- numeric(K)
  df_dtheta <- matrix(0, nrow = K, ncol = ncol(phi_mat))

  for (q in seq_along(gh$weights)) {
    th_q <- gh$theta_nodes[q]
    w_q  <- gh$weights[q]

    # Baseline severity Laplace transform L_{Z0}(th_q * s_tilt) precomputed on grid
    L_Z0 <- profiles$L_Z0_grid[q, ]  # Vector of length K

    # Negative Binomial PGF: P_N(u) = [1 + (lambda_j / r) * (1 - u)]^(-r)
    r_nb <- params$nb_dispersion
    log_phi_S <- complex(K)
    sens_weights <- matrix(0, nrow = nrow(phi_mat), ncol = K)

    for (j in seq_len(nrow(phi_mat))) {
      P_Nj <- (1 + (profiles$lambda[j] / r_nb) * (1 - L_Z0))^(-r_nb)
      term_j <- 1 - p_j[j] * (1 - P_Nj)
      log_phi_S <- log_phi_S + profiles$n_j[j] * log(term_j)

      # Exact logarithmic derivative factor from Eq. (39)
      sens_weights[j, ] <- profiles$n_j[j] * (-(1 - P_Nj) / term_j)
    }

    phi_S_q <- exp(log_phi_S)
    f_q <- Re(fft(phi_S_q, inverse = TRUE) / K) * tilt_factor
    f_mix <- f_mix + w_q * pmax(0, f_q)

    # Analytical gradient via single inverse FFT per parameter k (Eq. 39)
    for (k in seq_len(ncol(phi_mat))) {
      grad_spec_k <- phi_S_q * as.vector(dp_dtheta[, k] %*% sens_weights)
      df_qk <- Re(fft(grad_spec_k, inverse = TRUE) / K) * tilt_factor
      df_dtheta[, k] <- df_dtheta[, k] + w_q * df_qk
    }
  }

  # Normalize discrete density mass
  mass <- sum(f_mix) * dx
  f_mix <- f_mix / mass
  df_dtheta <- df_dtheta / mass

  list(x_grid = x_grid, density = f_mix, cdf = cumsum(f_mix) * dx, grad_density = df_dtheta)
}

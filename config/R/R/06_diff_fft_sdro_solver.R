# ==============================================================================
# R/06_diff_fft_sdro_solver.R
# Sinkhorn-DRO Subproblem & Linearized Chambolle-Pock Primal-Dual Solver
# ==============================================================================

# 1. Closed-Form Optimal Stop-Loss Priority d*_t (Proposition 4, Eq. 31)
solve_optimal_stoploss_d <- function(x_grid, cdf, params) {
  beta <- params$beta_cte
  theta_R <- params$theta_R
  L_max <- params$L_max
  d_min <- params$d_min

  kappa_R <- 1 / ((1 - beta) * (1 + theta_R)) - 1
  target_lhs <- theta_R / (1 + theta_R)

  # Search grid for d >= d_min
  idx_candidates <- which(x_grid >= d_min)
  best_d <- d_min
  min_residual <- Inf

  for (idx in idx_candidates) {
    d_val <- x_grid[idx]
    F_d <- cdf[idx]
    idx_cap <- which.min(abs(x_grid - (d_val + L_max)))
    F_d_L <- cdf[idx_cap]

    rhs <- target_lhs + kappa_R * (1 - F_d_L)
    res <- abs(F_d - rhs)
    if (res < min_residual) {
      min_residual <- res
      best_d <- d_val
    }
  }
  best_d
}

# 2. Inner Sinkhorn-DRO Dual Evaluation (Eq. 38 applied to total tail payoff)
eval_sinkhorn_dro <- function(x_grid, density, d_val, eps_W, params) {
  dx <- params$dx_fft
  S_max <- params$K_fft * dx
  s_norm <- x_grid / S_max
  d_norm <- d_val / S_max
  L_norm <- params$L_max / S_max
  beta <- params$beta_cte
  theta_R <- params$theta_R
  lam_e <- params$lambda_e

  # Total reinsurance-and-tail payoff l_bar(s; d) in normalized units (Section 3.4)
  payoff <- (1 / (1 - beta)) * pmax(0, s_norm - d_norm - L_norm) +
            (1 + theta_R) * pmin(pmax(0, s_norm - d_norm), L_norm)

  if (eps_W <= 0) {
    return(list(val = sum(payoff * density) * dx * S_max, weights = payoff))
  }

  # Optimize dual scalar xi > 0 via 1D Brent search
  dist_mat <- abs(outer(s_norm, s_norm, "-"))
  dual_obj <- function(xi) {
    if (xi <= 1e-6) return(1e12)
    exponent <- sweep(-xi * dist_mat, 2, payoff, "+") / (xi * lam_e)
    max_exp <- apply(exponent, 1, max)
    log_int <- max_exp + log(rowSums(exp(exponent - max_exp)) * (1 / length(s_norm)))
    xi * eps_W + xi * lam_e * sum(log_int * density) * dx
  }

  opt <- optimize(dual_obj, interval = c(1e-4, 50.0))
  xi_star <- opt$minimum

  # Worst-case effective payoff weights for envelope gradient
  exponent <- sweep(-xi_star * dist_mat, 2, payoff, "+") / (xi_star * lam_e)
  max_exp <- apply(exponent, 1, max)
  eff_payoff <- (xi_star * lam_e * (max_exp + log(rowSums(exp(exponent - max_exp)) / length(s_norm)))) * S_max

  list(val = opt$objective * S_max, weights = eff_payoff)
}

# 3. Box Projection onto Lapse-Safe Polytope B_t(pi_{t-1})
proj_lapse_safe <- function(theta, theta_prev, kappa_t) {
  lower <- theta_prev + log(1 - kappa_t)
  upper <- theta_prev + log(1 + kappa_t)
  pmin(pmax(theta, lower), upper)
}

# 4. Main Primal-Dual Chambolle-Pock Loop (Algorithm 1, Phase 3)
solve_diff_fft_sdro <- function(profiles, theta_init, theta_prev, phi_mat, eps_W, params) {
  theta <- theta_init
  n_cells <- length(unique(profiles$cell_id))
  mu_plus  <- numeric(n_cells)
  mu_minus <- numeric(n_cells)
  nu       <- 0.0

  mu_plus_bar  <- mu_plus
  mu_minus_bar <- mu_minus
  nu_bar       <- nu

  for (m in seq_len(params$max_iter)) {
    # Step 21: Mixture FFT density & analytical sensitivities
    fft_res <- compute_mixture_fft_and_grad(profiles, theta, theta_prev, phi_mat, params)

    # Step 22: Optimal Stop-Loss retention d*_t & Sinkhorn-DRO tail objective
    d_star <- solve_optimal_stoploss_d(fft_res$x_grid, fft_res$cdf, params)
    sdro_res <- eval_sinkhorn_dro(fft_res$x_grid, fft_res$density, d_star, eps_W, params)

    # Step 23: Envelope gradient of J_SDRO wrt theta (Eq. 34)
    grad_J <- as.vector(t(fft_res$grad_density) %*% sdro_res$weights) * params$dx_fft

    # Projected calibration residuals & margin constraint gradients (numerical Jacobian)
    cal_res <- compute_calibration_residuals(profiles, theta, theta_prev, phi_mat, params)
    margin_val <- compute_margin_constraint(profiles, theta, theta_prev, phi_mat, sdro_res$val, params)

    delta_mu_bar <- mu_plus_bar - mu_minus_bar
    grad_total <- grad_J + as.vector(t(cal_res$jac) %*% delta_mu_bar) + nu_bar * margin_val$grad

    # Step 24: Primal projected update (Eq. 40)
    theta_next <- proj_lapse_safe(theta - params$tau_theta * grad_total, theta_prev, params$kappa_t)

    # Step 25: Dual updates (Eqs. 41-43)
    cal_next <- compute_calibration_residuals(profiles, theta_next, theta_prev, phi_mat, params)
    mu_plus_next  <- pmax(0, mu_plus  + params$sigma_mu * (cal_next$b_gk - params$alpha_target))
    mu_minus_next <- pmax(0, mu_minus + params$sigma_mu * (-cal_next$b_gk - params$alpha_target))

    margin_next <- compute_margin_constraint(profiles, theta_next, theta_prev, phi_mat, sdro_res$val, params)
    nu_next <- pmin(params$nu_max, pmax(0, nu + params$sigma_nu * margin_next$val))

    # Step 26: Extrapolation
    mu_plus_bar  <- 2 * mu_plus_next  - mu_plus
    mu_minus_bar <- 2 * mu_minus_next - mu_minus
    nu_bar       <- 2 * nu_next       - nu

    # Step 27: Stopping criterion
    if (sqrt(sum((theta_next - theta)^2)) <= params$tol) {
      theta <- theta_next
      break
    }

    theta    <- theta_next
    mu_plus  <- mu_plus_next
    mu_minus <- mu_minus_next
    nu       <- nu_next
  }

  list(theta_opt = theta, d_opt = d_star, iterations = m)
}

# ==============================================================================
# config/params_fremtpl2.R
# Calibrated Parameters for freMTPL2 Simulation Study (Table 1 & Section 4.1)
# ==============================================================================

params <- list(
  # Reproducibility & Portfolio Structure
  seed            = 42,
  n0              = 50000,       # Active portfolio size
  M               = 4,           # Geographic macro-regions (IDF, RA, PACA, Other)
  Kg              = 8,           # Octile tariff cells per subgroup (P = 32 profiles)
  T_horizon       = 24,          # Underwriting periods
  t0_shock        = 6,           # Shock onset period
  g_shocked       = 2,           # Shocked subgroup: Rhone-Alpes (g* = 2)
  shock_magnitude = 0.5525,      # +55.25% asymmetric drift shock
  n_mc_reps       = 200,         # Outer Monte Carlo replications
  n_inner_traj    = 10000,       # Inner trajectories per period

  # Claim Frequency & Severity (freMTPL2 calibration)
  nb_dispersion   = 2.0,         # NegBin(r = 2.0, lambda_i0)
  max_claims      = 4,           # Capped claim count
  u_splice        = 4120.50,     # Log-Normal / Pareto threshold (90th percentile)
  alpha_pareto    = 2.65,        # Pareto tail index
  M_max           = 200000,      # Statutory policy limit (EUR)

  # Systemic Inflation Factor Theta_t: log(Theta_t) ~ N(-0.0385, 0.0770)
  theta_log_mean  = -0.0385,
  theta_log_var   = 0.0770,
  Q_gh            = 15,          # Gauss-Hermite quadrature nodes

  # Cash Flows & Behavioral Retention Schedule (Eq. 44)
  theta_I         = 0.35,        # Commercial loading
  c_adm           = 45.0,        # Per-policy servicing cost (EUR)
  c_churn         = 280.0,       # Churn replacement/acquisition cost (EUR)
  beta_0          = 2.944,       # Baseline intercept (p0(0) = 0.95)
  beta_1          = 10.90,       # Linear price sensitivity (Lp = 0.65)
  beta_2          = 85.0,        # Quadratic shock penalty beyond kappa_t

  # Stop-Loss Reinsurance Treaty
  d_min           = 10.85e6,     # Contractual attachment floor (EUR)
  L_max           = 9.50e6,      # Contractual layer capacity (EUR)
  theta_R         = 0.25,        # Reinsurance safety loading
  beta_cte        = 0.99,        # CTE confidence level (kappa_R = 79)

  # Governance & Diff-FFT-SDRO Solver (Algorithm 1)
  kappa_t         = 0.08,        # Per-period rate-change cap (8%)
  alpha_target    = 0.015,       # Relative multicalibration tolerance (1.5%)
  m_bar           = 0.04,        # Minimum expected profit margin (4%)
  delta_fwer      = 0.05,        # Family-wise error rate level
  K_fft           = 8192,        # FFT grid size
  dx_fft          = 5000.0,      # Grid step (S_max = 40.96 M EUR)
  eta_fft         = 1e-7,        # Exponential tilting parameter
  lambda_e        = 1e-2,        # Sinkhorn entropic regularization
  eps_W0          = 0.08,        # Initial Sinkhorn-Wasserstein radius
  eps_W_inf       = 0.02,        # Terminal Sinkhorn-Wasserstein radius
  tau_theta       = 1e-3,        # Primal step size
  sigma_mu        = 1e-2,        # Calibration dual step size
  sigma_nu        = 1e-2,        # Margin dual step size
  nu_max          = 5.0,         # Capped margin dual multiplier
  max_iter        = 500,         # Max Chambolle-Pock iterations
  tol             = 1e-5         # Convergence tolerance
)

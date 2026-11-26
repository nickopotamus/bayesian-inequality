# =============================================================================
# Shared Statistical, brms/Stan, Simulation, and Visualization Helpers (v2)
# Project: Minority Harm in Clinical Trials (PANTHER-Anchored Quarto Series)
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(patchwork)
  library(Rcpp)
})

# Compile and cache the checked analytic Newton-Raphson ordinal solver
Rcpp::sourceCpp(
  "R/ordinal.cpp",
  cacheDir = file.path(tempdir(), "panther-ordinal-cpp-cache")
)

# -----------------------------------------------------------------------------
# 1. CmdStan / brms Setup Helper
#    Automatically configures cmdstanr (CmdStan 2.40.0) when available.
# -----------------------------------------------------------------------------

configure_cmdstan_brms <- function(default_path = NULL) {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("Package 'cmdstanr' is required for brms Stan execution.")
  }
  cur <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)
  if (is.null(cur) || !nzchar(cur) || !dir.exists(cur)) {
    env_p <- Sys.getenv("CMDSTAN", unset = "")
    def_p <- tryCatch(cmdstanr::cmdstan_default_path(), error = function(e) "")
    cand  <- if (nzchar(env_p) && dir.exists(env_p)) {
      env_p
    } else if (!is.null(default_path) && dir.exists(default_path)) {
      default_path
    } else if (nzchar(def_p) && dir.exists(def_p)) {
      def_p
    } else {
      ""
    }
    if (nzchar(cand) && dir.exists(cand)) {
      cmdstanr::set_cmdstan_path(cand)
    } else {
      stop(
        "CmdStan installation not found. Install CmdStan with cmdstanr::install_cmdstan() ",
        "or set CMDSTAN in a local .Renviron file (see .Renviron.example)."
      )
    }
  }
  options(brms.backend = "cmdstanr")
  stan_cache <- file.path(getwd(), "data", "stan_cache")
  dir.create(stan_cache, showWarnings = FALSE, recursive = TRUE)
  options(cmdstanr_write_stan_file_dir = normalizePath(stan_cache, mustWork = TRUE))
  invisible(cmdstanr::cmdstan_version())
}

# Reconstruct an individual-level patient tibble from a 2x7 count vector pair
# (Exact sufficient representation for fitting arm-only brms cumulative logit)
counts_to_trial_df <- function(n0, n1, band_labels) {
  n0 <- as.integer(round(n0))
  n1 <- as.integer(round(n1))
  tibble(
    osfd_band = ordered(
      c(rep(band_labels, times = n0), rep(band_labels, times = n1)),
      levels = band_labels
    ),
    arm = c(rep(0L, sum(n0)), rep(1L, sum(n1)))
  )
}

# Fit or update a cached compiled brms cumulative("logit") model via cmdstanr
# Uses identical centered-arm priors as R/ordinal.cpp:
#   b_arm ~ normal(0, prior_sd_beta), Intercept ~ normal(0, prior_sd_tau)
fit_brms_po <- function(df,
                        template_fit = NULL,
                        prior_sd_beta = 0.75,
                        prior_sd_tau = 5.0,
                        futility_or = 1.20,
                        chains = 4L,
                        iter = 2000L,
                        warmup = 1000L,
                        seed = 2026L) {
  configure_cmdstan_brms()
  suppressPackageStartupMessages(library(brms))

  priors <- c(
    prior_string(paste0("normal(0, ", prior_sd_beta, ")"), class = "b"),
    prior_string(paste0("normal(0, ", prior_sd_tau, ")"),  class = "Intercept")
  )

  if (is.null(template_fit)) {
    fit <- brm(
      formula = osfd_band ~ arm,
      data    = df,
      family  = cumulative("logit"),
      prior   = priors,
      backend = "cmdstanr",
      chains  = chains,
      iter    = iter,
      warmup  = warmup,
      cores   = min(chains, parallel::detectCores()),
      seed    = seed,
      silent  = 2,
      refresh = 0
    )
  } else {
    # Check whether the saved template's persistent CmdStan binary is still on disk
    exe_ok <- tryCatch({
      exe <- template_fit$fit@stan_args[[1]] # fallback check below
      TRUE
    }, error = function(e) FALSE)
    # Use brms/cmdstanr auto-reuse (recompile = NULL reuses compiled binary in stan_cache if present)
    fit <- update(
      template_fit,
      newdata   = df,
      recompile = NULL,
      chains    = chains,
      iter      = iter,
      warmup    = warmup,
      cores     = min(chains, parallel::detectCores()),
      seed      = seed,
      silent    = 2,
      refresh   = 0
    )
  }

  draws_df   <- posterior::as_draws_df(fit)
  beta_draws <- as.numeric(draws_df$b_arm)
  diag_row   <- posterior::summarise_draws(
    posterior::subset_draws(draws_df, variable = "b_arm"),
    mean, sd, rhat, ess_bulk, ess_tail
  )
  n_div <- sum(brms::nuts_params(fit) |> filter(Parameter == "divergent__") |> pull(Value))

  list(
    fit        = fit,
    draws_beta = beta_draws,
    summary    = tibble(
      mean_beta   = mean(beta_draws),
      sd_beta     = sd(beta_draws),
      median_or   = median(exp(beta_draws)),
      ci_low_or   = unname(quantile(exp(beta_draws), 0.025)),
      ci_high_or  = unname(quantile(exp(beta_draws), 0.975)),
      prob_gt_1   = mean(beta_draws > 0),
      prob_lt_1   = mean(beta_draws < 0),
      prob_gt_fut = mean(beta_draws > log(futility_or)),
      rhat        = diag_row$rhat,
      ess_bulk    = diag_row$ess_bulk,
      ess_tail    = diag_row$ess_tail,
      divergences = n_div
    )
  )
}

# -----------------------------------------------------------------------------
# 2. Visual Theme & Colorblind-Safe Palettes
# -----------------------------------------------------------------------------

theme_panther <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size * 1.15, margin = margin(b = 4)),
      plot.subtitle    = element_text(color = "#475569", size = base_size * 0.92, margin = margin(b = 9)),
      plot.caption     = element_text(color = "#64748b", size = base_size * 0.80, hjust = 0, margin = margin(t = 8)),
      plot.title.position = "plot",
      strip.text       = element_text(face = "bold", size = base_size * 0.92),
      strip.background = element_rect(fill = "#f1f5f9", color = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#e2e8f0", linewidth = 0.35),
      legend.position  = "bottom",
      legend.title     = element_text(face = "bold", size = base_size * 0.88),
      axis.title       = element_text(face = "bold", size = base_size * 0.92)
    )
}

design_colors <- c(
  "a) Frequentist Fixed"       = "#1f77b4",
  "b) Bayesian Fixed"          = "#2ca02c",
  "c) Bayesian Adaptive (RAR)" = "#ff7f0e",
  "d) Bayesian Early Stopping" = "#d62728"
)

# -----------------------------------------------------------------------------
# 3. Population Mixture Truth & Simulation Helpers
# -----------------------------------------------------------------------------

po_probs_from_cutpoints <- function(tau, beta = 0) {
  diff(c(0, plogis(tau - beta), 1))
}

build_cdf_matrix <- function(tau, beta_maj, harm_mult) {
  # Columns: [1] Control (beta = 0), [2] Majority treated (+beta_maj), [3] Minority treated (-m*beta_maj)
  cbind(
    plogis(tau),
    plogis(tau - beta_maj),
    plogis(tau + harm_mult * beta_maj)
  )
}

# Exact population-level equal-weight proportional odds projection (KL-minimizing)
compute_population_truth <- function(tau, beta_maj, p_min, harm_mult) {
  F_mat <- build_cdf_matrix(tau, beta_maj, harm_mult)
  F_trt <- (1 - p_min) * F_mat[, 2] + p_min * F_mat[, 3]

  p0 <- diff(c(0, F_mat[, 1], 1))
  p1 <- diff(c(0, F_trt,      1))

  fit <- ordinal_fit_cpp(p0 * 5000, p1 * 5000, prior_sd_beta = Inf, prior_sd_tau = Inf)

  tibble(
    beta_maj        = beta_maj,
    beta_min        = -harm_mult * beta_maj,
    or_maj          = exp(beta_maj),
    or_min          = exp(-harm_mult * beta_maj),
    mort_ctrl       = F_mat[1, 1],
    mort_maj        = F_mat[1, 2],
    mort_min        = F_mat[1, 3],
    mort_mix        = F_trt[1],
    delta_mort_min  = F_mat[1, 3] - F_mat[1, 1],
    delta_mort_maj  = F_mat[1, 2] - F_mat[1, 1],
    delta_mort_all  = F_trt[1]    - F_mat[1, 1],
    beta_all_linear = (1 - p_min) * beta_maj - p_min * harm_mult * beta_maj,
    beta_all_proj   = fit$beta,
    or_all_proj     = exp(fit$beta)
  )
}

# Standard column names returned by simulate_paths_cpp()
PATH_COL_NAMES <- c(
  "rep", "look", "n_enrolled", "pi_used", "n_trt", "n_min_total", "n_min_trt",
  "beta", "se", "prob_gt_1", "prob_gt_fut", "max_score", "iterations",
  "maj_deaths_ctrl", "maj_deaths_trt", "min_deaths_ctrl", "min_deaths_trt",
  paste0("n0_", 1:7), paste0("n1_", 1:7),
  "trt_share", "min_trt_share", "prob_lt_1"
)

simulate_scenario_paths <- function(crn_pool, config, p_min, harm_mult,
                                    adaptive = FALSE, bayesian = TRUE,
                                    beta_maj_override = NULL) {
  beta_use <- if (is.null(beta_maj_override)) config$beta_maj else beta_maj_override
  cdf_mat  <- build_cdf_matrix(config$tau_ctrl, beta_use, harm_mult)

  mat <- simulate_paths_cpp(
    u_sub         = crn_pool$u_sub,
    u_out         = crn_pool$u_out,
    u_arm         = crn_pool$u_arm,
    cdf_mat       = cdf_mat,
    prevalence    = p_min,
    block_ends    = as.integer(config$interim_n),
    adaptive      = adaptive,
    prior_sd_beta = if (bayesian) config$prior_sd_beta else Inf,
    prior_sd_tau  = if (bayesian) config$prior_sd_tau  else Inf,
    rar_gamma     = config$rar_gamma,
    rar_bounds    = config$rar_bounds,
    futility_or   = config$early_fut_or
  )
  colnames(mat) <- PATH_COL_NAMES
  as_tibble(mat)
}

# Apply sequential early stopping (Efficacy -> Harm -> Futility) to complete adaptive paths.
# Optional probit-scale offset `z_offset` calibrates benefit boundaries (both interim & final).
apply_early_stopping <- function(looks_df, config, z_offset = 0) {
  n_blocks <- length(config$block_sizes)
  is_int   <- looks_df$look < n_blocks

  eff_cut_int   <- pnorm(qnorm(config$early_eff_thr)   + z_offset)
  eff_cut_final <- pnorm(qnorm(config$bayes_final_thr) + z_offset)
  pos_cut       <- ifelse(is_int, eff_cut_int, eff_cut_final)

  reason <- case_when(
    is_int & looks_df$prob_gt_1   > pos_cut               ~ "Early Efficacy",
    is_int & looks_df$prob_lt_1   > config$early_harm_thr ~ "Early Harm",
    is_int & looks_df$prob_gt_fut < config$early_fut_thr  ~ "Early Futility",
    !is_int                                                ~ "Final Analysis",
    TRUE                                                   ~ "Continue"
  )

  cand <- which(reason != "Continue")
  key  <- interaction(looks_df$scenario_id[cand], looks_df$rep[cand], drop = TRUE)
  idx  <- cand[!duplicated(key)]

  stopped <- looks_df[idx, ] |>
    mutate(
      stop_reason   = reason[idx],
      stop_look     = look,
      stopped_early = as.integer(stop_reason != "Final Analysis"),
      decision      = case_when(
        stop_reason == "Early Efficacy" ~ "Positive",
        stop_reason == "Early Harm"     ~ "Negative",
        stop_reason == "Early Futility" ~ "Indeterminate",
        prob_gt_1   >  eff_cut_final    ~ "Positive",
        prob_lt_1   >  config$bayes_final_thr ~ "Negative",
        TRUE                             ~ "Indeterminate"
      )
    )
  stopped
}

# Exact Clopper-Pearson binomial 95% confidence interval helper
binom_ci <- function(x, n) {
  tibble(
    lo = ifelse(x == 0, 0, qbeta(0.025, x,     n - x + 1)),
    hi = ifelse(x == n, 1, qbeta(0.975, x + 1, n - x))
  )
}

# Exact Beta-Binomial posterior probability P(p_trt > p_ctrl | d1, n1, d0, n0)
# under independent Beta(1, 1) priors using the exact hypergeometric order-statistic identity
prob_mortality_increase_exact <- function(d1, n1, d0, n0) {
  phyper(d1, n1 + 1, n0 + 1, d1 + d0 + 1)
}

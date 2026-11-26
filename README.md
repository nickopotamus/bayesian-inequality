# Minority Harm in Clinical Trials (`bayesian-inequality`, v2)

A reproducible 6-chapter Quarto simulation series in R (`tidyverse` + `brms` / CmdStan + checked `Rcpp` C++ ordinal engine) modeling the impact of an unstratified minority subpopulation with an opposing treatment response across four clinical trial designs:

- **Design (a):** Standard fixed-sample frequentist trial ($N = 1{,}040$, 1:1 allocation)
- **Design (b):** Fixed-sample trial analyzed with Bayesian cumulative logit methodology (`brms::cumulative("logit")`, centered-arm priors)
- **Design (c):** Adaptive Bayesian trial with 4-block Response-Adaptive Randomization (RAR, no early stopping)
- **Design (d):** Adaptive Bayesian trial with RAR and early stopping (both 2.5%-calibrated and uncalibrated PANTHER-style rules)

## Key v2 Features

- **Scale & precision:** $R = 1{,}000$ matched Common-Random-Number replicates $\times$ 99 scenarios = **99,000 trials per design (396,000 trials total)** powered by a checked analytic Newton-Raphson solver ([R/ordinal.cpp](R/ordinal.cpp)) with centered-arm cutpoint priors matching `brms`.
- **Live `brms` + CmdStan 2.40.0 HMC/NUTS:** Genuine Stan MCMC models in Chapters 3, 4, 5, and 6 for single-trial posterior case studies, posterior predictive checks, direct **boundary-targeted validation** (16,000 draws per check across fixed, RAR, and early-stopping looks), and a **full 7-band subgroup-interaction model** (`osfd_band ~ arm * subgroup`).
- **Audited calibration & comparators:** 20,000 fresh homogeneous-null + 10,000 pooled-cancellation calibration cohorts, stopping-vs-calibration decomposition, matched continuation counterfactuals, explicit mortality denominators, exploratory subgroup mortality veto (showing both $m = 2$ protection and $m = 0$ false-veto cost), and MD5 provenance hashes.

## Project Structure & Forward Data Pipeline

| File | Description | Outputs |
|---|---|---|
| `R/ordinal.cpp` | Checked analytic Newton-Raphson 7-band cumulative logit solver (`brms`-matched centered arm) | Compiled via `Rcpp` |
| `R/panther_helpers.R` | `brms`/CmdStan wrapper, CRN simulation helpers, exact hypergeometric veto, and plot theme | Shared utilities |
| `01-panther-dgp-and-grid.qmd` | PANTHER protocol anchoring vs. modeling choices, 7-band OSFDs, mortality sign reversal, 1,000-rep CRN pool | `data/01_config.rds`, `data/01_crn_pool.rds` |
| `02-design-a-frequentist.qmd` | Design (a): Fixed 1:1 frequentist MLE, 21-trial `MASS::polr` check, empirical 95% coverage | `data/02_frequentist_results.rds` |
| `03-design-b-bayesian-fixed.qmd` | Design (b): Live `brms`/`cmdstanr` HMC fits, `pp_check`, boundary validation, 99k sweep | `data/03_bayesian_fixed_results.rds`, `data/03_brms_template.rds` |
| `04-design-c-bayesian-adaptive.qmd` | Design (c): 4-block Thompson RAR, 396k look archive, live `brms` replay & imbalanced validation | `data/04_bayesian_adaptive_results.rds` |
| `05-design-d-bayesian-early-stopping.qmd` | Design (d): 2.5%-calibrated vs. uncalibrated stopping, 20k/10k null checks, matched continuation bias | `data/05_bayesian_early_stop_results.rds` |
| `06-synthesis-and-comparison.qmd` | Head-to-head comparison, decomposed contrasts, mortality veto + live `brms` interaction model, MD5 provenance | `data/06_comparison_summary.rds` |

## Rendering & Publishing on GitHub Pages

Copy `.Renviron.example` to `.Renviron` (gitignored) and point `CMDSTAN` to your local CmdStan installation (or run `cmdstanr::install_cmdstan()`), then render the full series:

```bash
quarto render
```

The rendered HTML website is written to `docs/` (including `docs/.nojekyll` so GitHub Pages serves Quarto's `site_libs/` assets cleanly without Jekyll processing). `data/` (113 MB of reproducible `.rds` outputs and Stan cache) and `notes/` are gitignored; `docs/` (~13 MB) is tracked so you can publish directly via **GitHub $\to$ Settings $\to$ Pages $\to$ Build and deployment: Deploy from a branch (`main`, `/docs`)**. `freeze: false` guarantees fresh end-to-end execution with zero stale caches on local re-renders.

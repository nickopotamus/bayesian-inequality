# Minority Harm in Clinical Trials (`bayesian-inequality`)

**Can a well-run clinical trial conclude that a drug works, even when it actively harms a minority of the patients enrolled?**

This project is an open, reproducible Quarto simulation series written in R (`tidyverse`, `brms` / Stan, and a fast compiled ordinal engine) that explores what happens when a treatment benefits the majority of patients in an "all-comer" clinical trial, yet is neutral or harmful to an unmeasured minority subgroup making up 1% to 49% of the trial.

## Plain-English Overview of the Four Trial Designs

Using the exact same simulated patient cohorts across every comparison, we test four common ways of running and analysing a clinical trial:

- **Design (a) — Standard Frequentist Trial:** Fixed sample size with 50:50 randomisation, analysed once at the end using a conventional statistical significance test (two-sided $p < 0.05$).
- **Design (b) — Fixed Bayesian Trial:** The exact same 50:50 trial, analysed at the end with Bayesian methods (`brms` / Stan) to report the direct probability that the drug helps or harms patients.
- **Design (c) — Adaptive Bayesian Trial (Response-Adaptive Randomisation):** Updates the randomisation odds midway through the trial so more new patients are steered toward whichever arm currently looks better, continuing to the planned sample size.
- **Design (d) — Adaptive Bayesian Trial with Early Stopping:** Adds formal interim stopping rules—halting the trial early if the pooled evidence for benefit, harm, or futility becomes overwhelming.

For every combination of minority size (1%–49%) and minority harm (from zero effect to twice the expected benefit in the opposite direction), we evaluate:

1.  **The all-comer verdict** (Positive, Indeterminate, or Negative) and the strength of evidence behind it.
2.  **The risk of actively harming the minority**—both **post-trial** (declaring a treatment effective for everyone when it harms the minority) and **in-trial** (how many enrolled minority patients receive the harmful arm during the study).

## Where to Start

- **New to clinical trial statistics? Start with the binary primer (`00-proseva-binary-primer.qmd`):** Anchored to the landmark [PROSEVA](https://www.nejm.org/doi/full/10.1056/NEJMoa1214103) trial of prone positioning in severe ARDS (Guérin et al., *NEJM* 2013), this standalone walkthrough uses a simple alive-or-dead at 28 days binary outcome (33% usual-care mortality vs. 18% majority mortality, $N = 464$) so all core trade-offs are visible in plain percentages.
- **Full platform-trial analysis (`01`–`06`):** Anchored to the international [PANTHER](https://panthertrial.org) ARDS platform trial (ISRCTN81435672 / NCT06384742), Chapters 1–6 scale the analysis up to an ordinal outcome (28-day Organ Support-Free Days, $N_{\max} = 1{,}040$) across 99 scenarios $\times$ 1,000 matched replicates (396,000 simulated trials), supported by live `brms` / Stan models, calibrated error checks, and two subgroup-aware comparators in Chapter 6.

## Project Structure & Forward Data Pipeline

Each chapter explains its statistical, coding, and visualisation choices inline and writes `.rds` outputs to `data/` that feed into subsequent chapters:

| File | What It Covers | Outputs |
|------------------------|------------------------|------------------------|
| `00-proseva-binary-primer.qmd` | **Binary primer (PROSEVA):** 28-day mortality ($N = 464$, 33% $\to$ 18%) across all four designs using pure R, `tidyverse`, and `brms` | `data/00_proseva_results.rds` |
| `01-panther-dgp-and-grid.qmd` | **PANTHER setup & data generation:** 28-day Organ Support-Free Days, scenario grid (1%–49% minority $\times$ 0 to $-2\times$ harm), and matched patient cohorts | `data/01_config.rds`, `data/01_crn_pool.rds` |
| `02-design-a-frequentist.qmd` | **Design (a) Frequentist Fixed:** 50:50 randomisation at $N = 1{,}040$ with proportional-odds MLE and coverage checks | `data/02_frequentist_results.rds` |
| `03-design-b-bayesian-fixed.qmd` | **Design (b) Bayesian Fixed:** Live `brms` / Stan models, posterior predictive checks, boundary validation, and direct comparison with Design (a) | `data/03_bayesian_fixed_results.rds`, `data/03_brms_template.rds` |
| `04-design-c-bayesian-adaptive.qmd` | **Design (c) Bayesian Adaptive (RAR):** 4-block response-adaptive allocation, full interim trajectory archive, and the in-trial exposure paradox | `data/04_bayesian_adaptive_results.rds` |
| `05-design-d-bayesian-early-stopping.qmd` | **Design (d) Early Stopping:** Interim efficacy, harm, and futility triggers; error calibration; and early-stop effect exaggeration | `data/05_bayesian_early_stop_results.rds` |
| `06-synthesis-and-comparison.qmd` | **Head-to-Head Synthesis:** Cross-design comparisons, mortality projections across policy denominators, and two measured-subgroup comparators | `data/06_comparison_summary.rds` |
| `R/ordinal.cpp` & `R/panther_helpers.R` | Compiled analytic proportional-odds solver, `brms` / `CmdStan` helpers, simulation utilities, and shared plotting theme | Shared utilities |

## Rendering and publishing

To reproduce all simulations and rebuild the website locally, copy `.Renviron.example` to `.Renviron` (gitignored) and set `CMDSTAN` to your local `CmdStan` installation (or install via `cmdstanr::install_cmdstan()`), then run:

``` bash
quarto render
```

The rendered HTML site is written to `docs/` (including `docs/.nojekyll` so GitHub Pages serves Quarto's `site_libs/` assets cleanly). Large reproducible simulation files in `data/` and working files in `notes/` are gitignored, while `docs/` (\~16 MB) is tracked so the site can be published directly via GitHub$\to$ Settings $\to$ Pages $\to$ Build and deployment: Deploy from a branch (`main`, `/docs`).

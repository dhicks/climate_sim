# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

This repo develops a Bayesian multilevel model for a real survey study of the climate for trans and nonbinary (TNBGQ) people in academic philosophy departments in the US, Canada, and UK. **There is no real survey data yet.** All work here is simulation-based: simulated ("fake") data is generated with known true parameter values, fit with a Stan model, and the recovered estimates are compared against the truth. Every change is evaluated by whether it improves parameter recovery, interval coverage, and MCMC diagnostics on simulated data.

The core statistical difficulty: TNBGQ people are a very small share of the population, so the survey asks *everyone* about their perception of local climate, and the model corrects for (a) systematic overestimation of climate by dominant groups and (b) two distinct kinds of demographic "missingness" (TNBGQ people leaving bad-climate departments; response rates differing by demographic group).

## Running things

Everything runs from R (tidyverse/cmdstanr). There is no test suite, package, or build step.

```r
source('climate_sim.R')   # full pipeline: simulate → fit → error analysis
```

`.Rprofile` wraps `source()` with `print.eval = TRUE` so implicit prints appear when using Positron's Source button.

To swap which Stan model is fit, edit the `cmdstan_model(here('stan', '<name>.stan'))` call near the "Fit stan model" header in [climate_sim.R](climate_sim.R#L174). `cmdstanr` compiles to an extensionless binary next to the `.stan` source (e.g. `stan/log-ratio`); these binaries are untracked and should not be committed.

Rendering the design notes: `quarto render climate_sim.qmd`.

## Architecture

### The pipeline in `climate_sim.R`

Three stages, in order, all in one script:

1. **Population simulation.** `squidSim::make_structure()` / `simulate_population()` build a balanced `state(50)/dept(5) + demo(3)` structure with known intercept, state/dept random effects, and demographic effects. The three demo groups stand in for cis men (`demoA`, the reference group), cis women (`demoB`), and TNBGQ (`demoC`).
2. **Two hand-written distortions** applied on top, because squidSim only produces balanced samples:
   - `unbalance_pop()` — reweights the sampling frame toward realistic demographic proportions *and* applies the climate effect on group presence (softmax of `log(target_prop) + climate_effect * climate`). This is missingness type 1.
   - `draw_sample()` — per-group response rates via a uniform draw. This is missingness type 2.

   The distinction matters: `dataf_sframe` is the sampling frame (everyone), `dataf` is the respondents. Department-level counts from *both* (`n_frame`, `n_resp`) are passed to Stan.
3. **Error analysis.** Compares posterior summaries against the true values retained in `true_df` / `climate_true`: mean error, coverage of the central 90% interval, rate of "high overestimates" (point estimate more than 2 above truth), plus per-component checks for intercept, states, departments, the TNBGQ `u` term, and the demographic/response-rate parameters.

Top-of-file constants (`intercept`, `demo_effects`, `demo_dist`, `resp_rates`) are the knobs for stress-testing.

### The Stan models

`stan/log-ratio.stan` is the current model — it is the one `climate_sim.R` fits and the only one with full explanatory comments. The others are earlier lineage, kept for reference:

- `multilevel.stan` → `multilevel-ncp.stan`: base multilevel model, then non-centered parameterization
- `multilevel-ncp-dummies.stan`, `multilevel-indiv-u.stan`, `bias.stan`: variations on how systematic error enters; `multilevel-indiv-u.stan` documents a *failure* (individual-level error is unidentified with one observation per person)
- `unbalanced.stan` → `dirichlet.stan` → `log-ratio.stan`: successive attempts at the demographic-missingness submodel

Key conventions in `log-ratio.stan` that recur across the lineage:

- **Reference-group indexing.** `u[1] = 0` pins the *largest* group (cis men) at zero error for identifiability, while the *unbiased* group (TNBGQ) is indexed **last**. So the estimand `theta[d]` includes `u[n_demo_cats]`, and posterior estimates of `pi_field` are relative to that pinning and cannot be read as actual field demographics.
- **`n_demo_cats` is forced to 3** via bounds plus a `reject()` in `transformed data`. The log-ratio construction (`mu_B`, `mu_C`) is hardcoded for three categories. Generalizing it means rewriting `transformed parameters`.
- **Non-centered everywhere**: `alpha_state_raw`, `alpha_dept_raw`, `z_Bd`, `z_Cd` are standard normals scaled by their `sigma`/`tau`.
- **Deliberately flat hyperpriors.** `sigma_state`/`sigma_dept ~ exponential(.001)` and `rho ~ beta(1,1)` are flat *on purpose* — tighter priors shrank extreme department values and pulled response rates toward 50%. The Stan compiler's "not unit scale" pedantic warnings here are expected. Similarly `dirichlet(20 * ...)` on `pi_field`: coefficients below ~20 put the modal component at 0 and wreck E-BFMI and R-hat.
- **The binomial `n_resp[d] ~ binomial(n_frame[d], dot_product(rho, pi_dept[d]))`** is what identifies `rho` separately from `pi_dept`; without it the two are tangled.

Inline comments in the Stan files record *why* a prior or parameterization was chosen and what broke with the alternative. Preserve that when editing — it is the accumulated record of what has already been tried.

### Supporting files

- [climate_sim.qmd](climate_sim.qmd) — model design notes in LaTeX, including the full generative specification and the two-types-of-missingness derivation. 
- [data/](data/) — reference data not yet wired into the model. `domains.csv` (email counts per institution in the sampling frame; **top row is gmail.com**, and the frame comes from 5 years of journal article metadata) and `laws.csv` (anti-trans laws by US state; **two header rows and a Grand Total row**, US only — so Canada/UK are missing values to be handled).
- `scratch/` — gitignored experiments; not part of the pipeline.
- [TODO.md](TODO.md) — the live work queue, grouped into bugs / lit review / write-up / model improvements / fake-data stress-testing.

## Working notes

- `fit$cmdstan_diagnose()` and low-ESS checks on `theta` run as part of the script.
- Fitting is slow enough (40-90 seconds per chain) that it is worth being deliberate about a run rather than iterating blindly.

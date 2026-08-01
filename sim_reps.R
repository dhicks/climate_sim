## Repeated simulation study of the climate model's recovery quality.
##
## `climate_sim.R` runs simulate -> fit -> error analysis exactly once, which
## can't distinguish "the model recovers climate well" from "that seed happened
## to go well." This script repeats that pipeline `n_reps` times at fixed true
## parameter values and summarizes four quality statistics for the
## department-level estimand `theta` across replicates.
##
## Results are cached one file per replicate, keyed by seed, under a directory
## named for the compiled model and the simulation configuration:
##
##     sim_reps/<model>-<exe hash>-cfg<config hash>/seed_<seed>.rds
##
## so different model versions and different `sim_config` settings never share a
## cache, and a long run can be interrupted and resumed. Replicates run in
## parallel across `n_workers` background R sessions, each of which runs its own
## `chains_per_rep` chains in parallel -- so the run occupies
## `n_workers * chains_per_rep` cores.
##
##     source('sim_reps.R')

library(tidyverse)
theme_set(theme_bw())
library(squidSim)

library(glue)
library(here)
library(fs)

library(cmdstanr)
library(posterior)

library(future)
library(furrr)

library(assertthat)
library(cli)

# Parameters ----
## True values, mirroring the constants at the top of climate_sim.R
intercept = -2
demo_effects = c(0, 1, -1)
demo_dist = c(.6, .35, .05)
resp_rates = c('demoA' = .05, 'demoB' = .1, 'demoC' = .95)
climate_effect = c(0, 0, .5)

## Study settings
n_reps = 3
frame_n = 5000
base_seed = 20260801

## Parallelism: `n_workers` replicates at a time, each running
## `chains_per_rep` chains, for `n_workers * chains_per_rep` cores in use
n_workers = 3
chains_per_rep = 4

## Sampler settings
iter_sampling = 2000
adapt_delta = .9

cache_dir = here('sim_reps')
out_dir = here('out')
stan_file = here('stan', 'log-ratio.stan')
dir_create(c(cache_dir, out_dir))

## Everything other than the model and the seed that determines a replicate's
## result. Hashed into the cache directory name, so changing any of these
## starts a fresh cache instead of silently mixing incompatible replicates.
## ANYTHING ADDED THAT AFFECTS RESULTS MUST BE LISTED HERE.
sim_config = lst(
      intercept,
      demo_effects,
      demo_dist,
      resp_rates,
      climate_effect,
      frame_n,
      chains_per_rep,
      iter_sampling,
      adapt_delta
)

## Draw all replicate seeds up front. `sample.int()` generates sequentially, so
## the first k seeds don't depend on `n_reps` -- raising `n_reps` extends the
## set rather than replacing it, and the cache stays valid.
set.seed(base_seed)
rep_seeds = sample.int(1e6, n_reps)

## Compile once here, in the parent session, so that the workers never race to
## write the executable. `pedantic` is off: the "not unit scale" warnings on the
## deliberately flat hyperpriors are expected (see CLAUDE.md) and would be
## reprinted on every one of `n_reps` fits.
cmdstan_model(stan_file)

#' Hash a Stan model's generated C++
#'
#' Identifies a model by what stanc emits rather than by its source text, so
#' that comment and whitespace edits don't change the id but changes to priors
#' or parameterization do.
#'
#' @param stan_file Path to the Stan source
#' @param n Characters of the hash to keep
#' @return A length-1 character hash
model_hash = function(stan_file, n = 6) {
      hpp = file_temp(ext = 'hpp')
      ## Guarded: stanc writes nothing when it fails, and an ENOENT here would
      ## mask the error below
      on.exit(if (file_exists(hpp)) file_delete(hpp))

      ## stanc bakes the model name and the source path into its output, both
      ## derived from where the file lives; pin the one and strip the other so
      ## the hash doesn't depend on the checkout location
      status = system2(
            path(cmdstan_path(), 'bin', 'stanc'),
            c(
                  glue('--o={shQuote(hpp)}'),
                  '--name=sim_reps_model',
                  shQuote(stan_file)
            ),
            stdout = FALSE,
            stderr = FALSE
      )
      assert_that(status == 0, msg = glue('stanc failed on {stan_file}'))

      read_lines(hpp) |>
            str_replace_all(fixed(as.character(stan_file)), 'model.stan') |>
            rlang::hash() |>
            substr(1, n)
}

## Cache identity. Hashing the generated C++ rather than the compiled binary:
## the linker embeds build-varying bytes, so any recompile -- even after a
## comment edit -- would otherwise orphan the cache.
model_id = glue(
      '{path_ext_remove(path_file(stan_file))}-{model_hash(stan_file)}'
)
config_id = glue('cfg{substr(rlang::hash(sim_config), 1, 6)}')
run_dir = path(cache_dir, glue('{model_id}-{config_id}'))
dir_create(run_dir)

## Snapshot the exact source and configuration alongside the results, so that a
## hash you no longer recognize is one `diff` away from being explained
file_copy(stan_file, path(run_dir, 'model.stan'), overwrite = TRUE)
write_rds(sim_config, path(run_dir, 'config.rds'))

cli_alert_info('Cache directory: {run_dir}')

plan(multisession, workers = n_workers)
cli_alert_info(
      'Using {n_workers} workers x {chains_per_rep} chains = {n_workers * chains_per_rep} cores of {parallel::detectCores()}'
)

# Simulation helpers ----
## `unbalance_pop()` and `draw_sample()` are copied verbatim from
## climate_sim.R (lines 75-117) rather than sourced, because that script is a
## top-to-bottom pipeline that would run a full fit on `source()`. Keeping them
## identical is what makes single-run and repeated-run results comparable.

## squidSim can only create balanced samples
## "unbalance" the sample to reflect unbalance in the population,
## ie, significantly fewer cis women than cis men, and very small pop of TNBGQ
## folks
#' @param df Input dataframe
#' @param target_prop Target proportions for each demographic group
#' @param climate_effect Impact of climate on presence of demographic group (positive values mean worse climate reduces presence of group)
#' @param ... Parameters passed to `slice_sample()`, e.g., `n` to set output size
#' @details
#' Target proportions are combined with climate effects first as `target_prop * exp(climate_effect * climate)`, then normalizing. This is equivalent to `softmax(log(target_prop) + climate_effect * climate)`.
#'
unbalance_pop = function(
      df,
      target_prop = c(.6, .35, .05),
      climate_effect = c(0, 0, .5),
      ...
) {
      weights_df = df |>
            distinct(dept, climate, demo) |>
            mutate(
                  weight = case_match(
                        demo,
                        'demoA' ~ target_prop[1] *
                              exp(climate_effect[1] * climate),
                        'demoB' ~ target_prop[2] *
                              exp(climate_effect[2] * climate),
                        'demoC' ~ target_prop[3] *
                              exp(climate_effect[3] * climate),
                  )
            ) |>
            group_by(dept) |>
            mutate(weight = weight / sum(weight)) |>
            ungroup()

      df |>
            left_join(weights_df, by = c('dept', 'climate', 'demo')) |>
            slice_sample(..., weight_by = weight) |>
            select(!weight)
}

## Draw the sample from the sampling frame, including differential response rates
#' @param df Input dataframe
#' @param resp_rates Named vector of response rates for each group
draw_sample = function(
      df,
      resp_rates = c('demoA' = 0.1, 'demoB' = 0.2, 'demoC' = 0.95),
      ...
) {
      df |>
            mutate(rho = resp_rates[demo], draw = runif(n())) |>
            filter(draw < rho) |>
            select(!rho, draw)
}

#' Simulate one population, sampling frame, and set of respondents
#'
#' Wraps the population-simulation stage of climate_sim.R (lines 24-161).
#'
#' @param seed Integer seed for this replicate
#' @return List with the respondent data (`dataf`), the sampling frame
#'   (`dataf_sframe`), and the true department climate values (`climate_true`),
#'   the latter ordered by department index
simulate_once = function(seed) {
      set.seed(seed)

      datas = make_structure(
            'state(50)/dept(5) + demo(3)',
            level_names = list(demo = c('demoA', 'demoB', 'demoC')),
            repeat_obs = 3 * 10
      )

      sim = simulate_population(
            data_structure = datas,
            response_names = 'c_rep',
            parameters = list(
                  intercept = intercept,
                  state = list(fixed = FALSE, mean = 0, vcov = 1),
                  dept = list(fixed = FALSE, mean = 0, vcov = 1),
                  demo = list(
                        fixed = TRUE,
                        beta = demo_effects,
                        names = c('demoA', 'demoB', 'demoC')
                  ),
                  observation = list(
                        names = 'err_individual',
                        mean = 0,
                        vcov = 2
                  ),
                  residual = list(vcov = 1)
            )
      )

      ## `climate` is the climate as perceived by the unbiased group (TNBGQ,
      ## the last demographic level), so it carries `last(demo_effects)`
      dataf_sframe = get_population_data(sim) |>
            as_tibble() |>
            mutate(
                  climate = intercept +
                        state_effect +
                        dept_effect +
                        last(demo_effects),
                  across(c(state, dept), as.character)
            ) |>
            unbalance_pop(
                  n = frame_n,
                  target_prop = demo_dist,
                  climate_effect = climate_effect
            )

      dataf = draw_sample(dataf_sframe, resp_rates = resp_rates)

      true_df = dataf_sframe |>
            select(state, dept, state_effect, dept_effect, climate) |>
            distinct() |>
            arrange(as.integer(dept))

      assert_that(nrow(dataf) > 0)

      list(
            dataf = dataf,
            dataf_sframe = dataf_sframe,
            climate_true = true_df$climate
      )
}

#' Assemble the Stan data list for one replicate
#'
#' Follows climate_sim.R lines 179-191, with two robustness fixes needed for
#' unattended repeated runs: departments with zero respondents are filled in,
#' and `dept_state` is explicitly ordered by department index (Stan indexes it
#' as `dept_state[d]`, but `slice_sample()` leaves the frame in random row
#' order, so an unsorted `distinct()` would misalign states to departments).
#'
#' @param sim_data Output of `simulate_once()`
build_data_list = function(sim_data) {
      dept_sframe = count(sim_data$dataf_sframe, dept, name = 'dept_tot') |>
            mutate(dept = as.integer(dept)) |>
            arrange(dept)

      dept_samp = count(sim_data$dataf, dept, name = 'dept_resp') |>
            mutate(dept = as.integer(dept)) |>
            complete(dept = dept_sframe$dept, fill = list(dept_resp = 0L)) |>
            arrange(dept)

      dept_state = distinct(sim_data$dataf_sframe, dept, state) |>
            mutate(across(c(dept, state), as.integer)) |>
            arrange(dept)

      assert_that(
            length(sim_data$climate_true) == nrow(dept_sframe),
            nrow(dept_state) == nrow(dept_sframe),
            all(dept_samp$dept_resp <= dept_sframe$dept_tot)
      )

      list(
            N = nrow(sim_data$dataf),
            n_states = n_distinct(sim_data$dataf$state),
            n_depts = nrow(dept_sframe),
            n_demo_cats = n_distinct(sim_data$dataf$demo),
            c_rep = sim_data$dataf$c_rep,
            state = as.integer(sim_data$dataf$state),
            dept = as.integer(sim_data$dataf$dept),
            demo = as.integer(as.factor(sim_data$dataf$demo)),
            dept_state = dept_state$state,
            n_frame = dept_sframe$dept_tot,
            n_resp = dept_samp$dept_resp
      )
}

# Quality statistics ----

#' Per-department errors for one fit
#'
#' @param fit A `cmdstanr` fit object
#' @param climate_true True department climate values, ordered by department
theta_errors = function(fit, climate_true) {
      fit$summary(variables = 'theta') |>
            mutate(
                  dept = as.integer(str_extract(variable, '[0-9]+')),
                  climate_true = climate_true,
                  err = mean - climate_true,
                  width = q95 - q5,
                  high_over = err > 2,
                  true_in_interval = between(climate_true, q5, q95)
            ) |>
            select(
                  dept,
                  climate_true,
                  mean,
                  q5,
                  q95,
                  err,
                  width,
                  high_over,
                  true_in_interval,
                  rhat,
                  ess_tail
            )
}

#' Collapse per-department errors to the four quality statistics
#'
#' Definitions match climate_sim.R lines 225-248 so that single-run and
#' repeated-run numbers are directly comparable. Fit-health columns are carried
#' alongside so that pathological draws can be filtered rather than silently
#' averaged in.
#'
#' @param err_df Output of `theta_errors()`
#' @param fit A `cmdstanr` fit object
quality_stats = function(err_df, fit) {
      diagnostics = fit$diagnostic_summary(quiet = TRUE)

      tibble(
            mean_err = mean(err_df$err),
            median_width = median(err_df$width),
            coverage = mean(err_df$true_in_interval),
            high_over_rate = mean(err_df$high_over),
            n_divergent = sum(diagnostics$num_divergent),
            n_max_treedepth = sum(diagnostics$num_max_treedepth),
            min_ebfmi = min(diagnostics$ebfmi),
            max_rhat = max(err_df$rhat),
            min_ess_tail = min(err_df$ess_tail),
            runtime_s = fit$time()$total
      )
}

# Replicate driver ----

#' Run (or restore from cache) a single replicate
#'
#' Writes `<run_dir>/seed_<seed>.rds` holding the one-row statistics summary,
#' the per-department errors, and enough provenance to interpret them later. If
#' that file already exists the replicate is skipped, which is what makes a long
#' run resumable. Errors are caught and cached as a failure row so one bad
#' replicate can't kill the run.
#'
#' @param seed Integer seed identifying this replicate
run_rep = function(seed) {
      cache_file = path(run_dir, glue('seed_{seed}'), ext = 'rds')

      if (file_exists(cache_file)) {
            return(invisible(NULL))
      }

      ## Provenance carried in every payload, so results from different model
      ## versions and configurations can be bound together and faceted
      provenance = list(
            seed = seed,
            base_seed = base_seed,
            model_id = as.character(model_id),
            config_id = as.character(config_id),
            cmdstan_version = cmdstan_version(),
            run_at = Sys.time()
      )

      result = tryCatch(
            {
                  sim_data = simulate_once(seed)

                  ## Each worker is a fresh R session and needs its own handle
                  ## to the executable. Compilation already happened in the
                  ## parent, so this is a fast up-to-date check, and the R6
                  ## model object never has to cross the worker boundary.
                  fit = cmdstan_model(stan_file)$sample(
                        data = build_data_list(sim_data),
                        seed = seed,
                        chains = chains_per_rep,
                        parallel_chains = chains_per_rep,
                        iter_sampling = iter_sampling,
                        adapt_delta = adapt_delta,
                        refresh = 0,
                        show_messages = FALSE,
                        ## Metropolis-rejection notices fire routinely during
                        ## warmup and would flood a many-replicate run
                        show_exceptions = FALSE
                  )

                  err_df = theta_errors(fit, sim_data$climate_true)

                  list(
                        stats = quality_stats(err_df, fit) |>
                              mutate(!!!provenance, error = NA_character_),
                        errors = mutate(err_df, seed = seed),
                        config = sim_config
                  )
            },
            error = function(e) {
                  cli_alert_danger(
                        'Replicate with seed {seed} failed: {conditionMessage(e)}'
                  )
                  list(
                        stats = as_tibble(provenance) |>
                              mutate(error = conditionMessage(e)),
                        errors = NULL,
                        config = sim_config
                  )
            }
      )

      write_rds(result, cache_file, compress = 'gz')
      ## Nothing is returned across the worker boundary: results are collected
      ## from the cache afterwards, so the parent stays small no matter how
      ## many replicates run
      invisible(NULL)
}

# Run the study ----
cli_h1('Running {n_reps} replicates')
cli_alert_info(
      '{sum(file_exists(path(run_dir, glue("seed_{rep_seeds}"), ext = "rds")))} of {n_reps} already cached'
)

## `chunk_size = 1` hands out one replicate at a time, so a worker that draws a
## slow fit doesn't hold up a queue of its own. `seed = TRUE` quiets furrr's
## parallel-RNG warning; the actual seeding is explicit, via `rep_seeds`.
future_walk(
      rep_seeds,
      run_rep,
      .options = furrr_options(
            seed = TRUE,
            chunk_size = 1,
            globals = c(
                  'run_rep',
                  'simulate_once',
                  'build_data_list',
                  'theta_errors',
                  'quality_stats',
                  'unbalance_pop',
                  'draw_sample',
                  'run_dir',
                  'stan_file',
                  'sim_config',
                  'base_seed',
                  'model_id',
                  'config_id',
                  'chains_per_rep',
                  'iter_sampling',
                  'adapt_delta',
                  'intercept',
                  'demo_effects',
                  'demo_dist',
                  'resp_rates',
                  'climate_effect',
                  'frame_n'
            ),
            packages = c(
                  'dplyr',
                  'tidyr',
                  'tibble',
                  'stringr',
                  'readr',
                  'purrr',
                  'fs',
                  'squidSim',
                  'cmdstanr',
                  'posterior',
                  'assertthat',
                  'cli',
                  'glue'
            )
      ),
      .progress = TRUE
)

## Shut the worker sessions down; everything below runs in the parent
plan(sequential)

# Collect results ----
cli_h1('Collecting results')

## Every cached replicate for this model and configuration, not just the
## `n_reps` seeds this run was asked for: they're all valid draws from the same
## design, and more of them is strictly better for the Monte Carlo estimates.
## `base_seed` is recorded per replicate if you need to filter.
results = dir_ls(run_dir, regexp = 'seed_[0-9]+[.]rds$') |>
      map(read_rds)

stats_df = map(results, 'stats') |>
      list_rbind() |>
      arrange(seed)

theta_df = map(results, 'errors') |>
      list_rbind()

n_failed = sum(!is.na(stats_df$error))
if (n_failed > 0) {
      cli_alert_danger('{n_failed} of {nrow(stats_df)} replicates failed')
}

## Only completed replicates enter the summaries
stats_ok = filter(stats_df, is.na(error))
assert_that(nrow(stats_ok) > 0, msg = 'No replicate completed successfully')

cli_alert_info('Quality statistics across {nrow(stats_ok)} replicates')
stats_ok |>
      summarize(across(
            c(mean_err, median_width, coverage, high_over_rate),
            lst(mean, median, sd, min, max)
      )) |>
      pivot_longer(
            everything(),
            names_to = c('stat', '.value'),
            names_pattern = '(.*)_(mean|median|sd|min|max)$'
      )

cli_alert_info('Fit diagnostics across replicates')
stats_ok |>
      summarize(across(
            c(n_divergent, max_rhat, min_ess_tail, min_ebfmi, runtime_s),
            lst(median, max)
      )) |>
      glimpse()

# Summary plots ----
cli_h1('Summary plots')

stat_labels = c(
      mean_err = 'Mean error',
      median_width = 'Median 90% interval width',
      coverage = '90% interval coverage',
      high_over_rate = 'High overestimate rate'
)

## Nominal/ideal value for each statistic; NA where there isn't one
stat_targets = tibble(
      stat = names(stat_labels),
      target = c(0, NA, .90, 0)
) |>
      mutate(stat = factor(stat_labels[stat], levels = stat_labels))

stats_long = stats_ok |>
      select(seed, all_of(names(stat_labels))) |>
      pivot_longer(!seed, names_to = 'stat', values_to = 'value') |>
      mutate(stat = factor(stat_labels[stat], levels = stat_labels))

## 1. Distribution of each quality statistic across replicates
plot_dist = ggplot(stats_long, aes(value)) +
      geom_histogram(bins = 30, fill = '#2166ac', color = 'white') +
      geom_vline(
            data = stat_targets,
            aes(xintercept = target),
            color = '#d73027',
            linewidth = 1
      ) +
      geom_vline(
            data = summarize(stats_long, value = mean(value), .by = stat),
            aes(xintercept = value),
            linetype = 'dashed'
      ) +
      facet_wrap(vars(stat), scales = 'free') +
      labs(
            x = 'Value',
            y = 'Replicates',
            title = glue(
                  'Recovery quality across {nrow(stats_ok)} replicates'
            ),
            subtitle = glue(
                  'Red: nominal value. Dashed: mean across replicates. ',
                  '{model_id}-{config_id}'
            )
      )
plot_dist

## 2. Coverage against nominal 90%, with Monte Carlo uncertainty.
## Replicates are independent, so the SE of mean coverage is sd / sqrt(n_reps);
## departments within a replicate are not independent and are not pooled here.
coverage_df = stats_ok |>
      summarize(
            estimate = mean(coverage),
            se = sd(coverage) / sqrt(n()),
            n = n()
      ) |>
      mutate(
            conf_low = estimate - 1.96 * se,
            conf_high = estimate + 1.96 * se
      )

plot_coverage = ggplot(coverage_df, aes(estimate, '')) +
      geom_vline(xintercept = .90, color = '#d73027', linewidth = 1) +
      geom_pointrange(
            aes(xmin = conf_low, xmax = conf_high),
            color = '#2166ac'
      ) +
      labs(
            x = 'Mean 90% interval coverage (±1.96 Monte Carlo SE)',
            y = NULL,
            title = 'Is coverage actually 90%?',
            subtitle = 'Red line: nominal coverage'
      )
plot_coverage

## 3. Precision against bias: are wide intervals buying the coverage?
plot_precision = ggplot(
      stats_ok,
      aes(mean_err, median_width, fill = coverage)
) +
      geom_vline(xintercept = 0, linetype = 'dashed') +
      geom_point(shape = 21, size = 2, stroke = .3, color = 'grey30') +
      scale_fill_gradient2(
            low = '#d73027',
            mid = '#ffffff',
            high = '#2166ac',
            midpoint = .90
      ) +
      labs(
            x = 'Mean error',
            y = 'Median 90% interval width',
            fill = 'Coverage',
            title = 'Precision vs. bias, one point per replicate'
      )
plot_precision

## 4. Pooled error against true climate, the many-replicate version of the
## error plot in climate_sim.R. Systematic overestimation at bad-climate
## departments shows up here as a downward slope.
plot_pooled = ggplot(theta_df, aes(climate_true, err)) +
      geom_hline(yintercept = 0, color = '#d73027') +
      geom_bin_2d(bins = 50) +
      scale_fill_viridis_c(trans = 'log10') +
      geom_smooth(method = 'lm', color = 'black') +
      labs(
            x = 'True department climate',
            y = 'Error (posterior mean − truth)',
            fill = 'Departments',
            title = 'Pooled department-level error across replicates'
      )
plot_pooled

## Save ----
walk2(
      lst(plot_dist, plot_coverage, plot_precision, plot_pooled),
      c('quality_dist', 'coverage', 'precision', 'pooled_error'),
      \(p, nm) {
            ggsave(
                  path(
                        out_dir,
                        glue('sim_reps_{model_id}-{config_id}_{nm}'),
                        ext = 'png'
                  ),
                  plot = p,
                  width = 8,
                  height = 6,
                  dpi = 250
            )
      }
)

cli_alert_success('Plots written to {out_dir}')

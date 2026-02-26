library(tidyverse)
theme_set(theme_bw())
library(squidSim)

library(glue)
library(here)

library(cmdstanr)
library(posterior)
library(bayesplot)

library(cli)

## squidSim model -----
cli_h1('squidSim model')
datas = make_structure(
      'state(50)/dept(5) + demo(3)',
      level_names = list(demo = c('demoA', 'demoB', 'demoC')),
      repeat_obs = 3 * 10
)

intercept = -3
demo_effects = c(0, 1, -1)

cli_alert_info('Intercept: {intercept}')
cli_alert_info('Demographic effects: {demo_effects}')

sim = simulate_population(
      data_structure = datas,
      response_names = 'c_rep',
      parameters = list(
            intercept = intercept,
            state = list(
                  fixed = FALSE,
                  mean = 0,
                  vcov = 1
            ),
            dept = list(
                  fixed = FALSE,
                  mean = 0,
                  vcov = 1
            ),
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
            residual = list(
                  vcov = 1
            )
      ),
      ## Using MAR/MNAR to rebalance demographics won't work w/ categorical
      # sample_type = 'missing',
      # sample_param = '.1 * (demo == "demoA")'
)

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

## Model differential nonresponse across demographic groups
#' @param df Input dataframe
#' @param resp_rates Named vector of response rates for each group
#' @param ... Parameters passed to `slice_sample()`
nonresponse = function(
      df,
      resp_rates = c('demoA' = 0.1, 'demoB' = 0.2, 'demoC' = 0.95),
      ...
) {
      df |>
            mutate(weight = resp_rates[demo]) |>
            slice_sample(..., weight_by = weight) |>
            select(!weight)
}

dataf = get_population_data(sim) |>
      as_tibble() |>
      mutate(
            climate = intercept +
                  state_effect +
                  dept_effect +
                  last(demo_effects),
            across(c(state, dept), as.character)
      ) |>
      unbalance_pop(n = 5000) |> # n sets size of population
      nonresponse(n = 2000) # n sets size of sample

## Demographic distribution
cli_alert_info('Demographic distribution')
count(dataf, demo) |>
      mutate(share = n / sum(n))
## Distribution of num. responses by dep't
cli_alert_info('Distribution of department sizes')
count(dataf, dept) |>
      count(n, name = 'nn')

## Extract true climate values
true_df = dataf |>
      select(state, dept, state_effect, dept_effect, climate) |>
      distinct()

climate_true = true_df$climate

cli_alert_info('True climate values')
dataf |>
      select(dept, climate) |>
      distinct() |>
      summarize(across(climate, lst(mean, median, sd, min, max)))

# simulated_variance(sim)

{}
# Fit multilevel model: stan ----
cli_h1('Fitting model')
model = cmdstan_model(
      here('stan', 'unbalanced.stan'),
      pedantic = TRUE
)

data_list = list(
      N = nrow(dataf),
      n_states = n_distinct(dataf$state),
      n_depts = n_distinct(dataf$dept),
      n_demo_cats = n_distinct(dataf$demo),
      c_rep = dataf$c_rep,
      state = as.integer(dataf$state),
      dept = as.integer(dataf$dept),
      demo = as.integer(as.factor(dataf$demo)),
      dept_state = as.integer(distinct(dataf, dept, state)$state)
)

fit <- model$sample(
      data = data_list,
      seed = 1234,
      chains = 4,
      parallel_chains = 4,
      iter_sampling = 2000,
      adapt_delta = .9,
      refresh = 500 # print update every 500 iters
)

cli_h2('Stan diagnostics')
fit$cmdstan_diagnose()

cli_alert_info('Check for low ESS')
fit$summary(variables = 'theta') |>
      arrange(ess_tail)

# Error ----
cli_h1('Error analysis')

## Overall climate ----
cli_h2('Overall climate estimates')
cli_alert_info('Width of centered 90% posterior interval')
fit$summary(variables = 'theta') |>
      mutate(spread = q95 - q5) |>
      pull(spread) |>
      summary()

cli_alert_info('True climate values')
summary(climate_true)
# sd(climate_true)

err_df = fit$summary(variables = 'theta') |>
      mutate(
            dept = {
                  str_extract(variable, '[0-9]+') |>
                        as.integer()
            },
            climate_true = climate_true,
            err = mean - climate_true,
            err_abs = abs(err),
            err_rel = err_abs / sd(climate_true),
            high_over = err > 2,
            true_in_interval = between(climate_true, q5, q95)
      )
cli_alert_warning('Mean error: {mean(err_df$err)}')

cli_alert_warning('Share of estimates within 90% interval')
count(err_df, true_in_interval) |>
      mutate(share = n / sum(n))

## Rate of "high overestimates," point estimate more than 2 > true
cli_alert_warning('Rate of high overestimates')
err_df |>
      count(high_over) |>
      mutate(share = n / sum(n))


ggplot(err_df, aes(climate_true, err, color = true_in_interval)) +
      geom_hline(yintercept = 0) +
      geom_segment(aes(yend = 0)) +
      geom_point() +
      geom_smooth(method = 'lm', group = 1L, color = 1L) +
      ggtitle('Overall climate estimate error distribution')


cli_h2('Component estimates')
## Intercept ----
cli_h3('Intercept')
cli_alert_info('Intercept true value: {intercept}')
cli_alert_info('Estimates')
fit$summary(variables = 'intercept')
cli_alert_info(
      "PE error: {fit$summary(variables = 'intercept')$mean - intercept}"
)
cli_alert_warning('IE contains true value: ')
between(
      intercept,
      fit$summary(variables = 'intercept')$q5,
      fit$summary(variables = 'intercept')$q95
)

## States ----
cli_h3('States')
state_df = fit$summary(variables = 'alpha_state') |>
      mutate(state = str_extract(variable, '[0-9]+')) |>
      full_join(distinct(true_df, state, state_effect), by = 'state') |>
      select(state, state_effect, mean, q5, q95) |>
      mutate(
            true_in_interval = between(state_effect, q5, q95),
            err = mean - state_effect
      )

cli_alert_warning('Mean error: {mean(state_df$err)}')

ggplot(state_df, aes(state_effect, err, color = true_in_interval)) +
      geom_hline(yintercept = 0, linetype = 'dashed') +
      geom_point() +
      geom_pointrange(aes(ymax = err, ymin = 0)) +
      stat_smooth(method = 'lm', color = 'black') +
      ggtitle('State error distributions')

## Departments ----
cli_h3('Departments')
dept_df = fit$summary(variables = 'alpha_dept') |>
      mutate(dept = str_extract(variable, '[0-9]+')) |>
      full_join(distinct(true_df, dept, dept_effect), by = 'dept') |>
      select(dept, dept_effect, mean, q5, q95) |>
      mutate(
            true_in_interval = between(dept_effect, q5, q95),
            err = mean - dept_effect
      )
cli_alert_warning('Mean error: {mean(dept_df$err)}')

ggplot(dept_df, aes(dept_effect, err, color = true_in_interval)) +
      geom_hline(yintercept = 0, linetype = 'dashed') +
      geom_point() +
      geom_pointrange(aes(ymax = err, ymin = 0), alpha = .5) +
      stat_smooth(method = 'lm', color = 'black') +
      ggtitle('Department error distributions')


## Demographic group ----
cli_h3('Demographic group')
cli_alert_info('True effect: {last(demo_effects)}')
cli_alert_info('Estimates')
fit$summary(variables = glue('u[{length(demo_effects)}]'))
cli_alert_info(
      "PE error: {fit$summary(variables = glue('u[{length(demo_effects)}]'))$mean - last(demo_effects)}"
)
cli_alert_warning('IE contains true value: ')
between(
      last(demo_effects),
      fit$summary(variables = glue('u[{length(demo_effects)}]'))$q5,
      fit$summary(variables = glue('u[{length(demo_effects)}]'))$q95
)

cli_alert_info('Demographic distribution')
count(dataf, demo) |>
      mutate(share = n / sum(n))
fit$summary(variables = c('gamma', 'rho', 'beta_climate'))

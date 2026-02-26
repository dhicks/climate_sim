// <<https://claude.ai/chat/9d7bf46c-cdfb-41cc-b9a2-73c84497db81>>
data {
  int<lower=1> N; // number of observations
  int<lower=1> n_states; // number of states
  int<lower=1> n_depts; // number of departments (total across all states)
  int<lower=1> n_demo_cats; // number of demographic categories
  
  vector[N] c_rep; // response variable: reported climate score
  array[N] int<lower=1, upper=n_states> state; // state index for each obs
  array[N] int<lower=1, upper=n_depts> dept; // department index for each obs
  array[N] int<lower=1, upper=n_demo_cats> demo; // demo category for each obs
  
  // Nesting: which state each department belongs to
  array[n_depts] int<lower=1, upper=n_states> dept_state;
}
parameters {
  real intercept; // overall intercept or "baseline" climate alpha
  vector[n_demo_cats - 1] u_raw; // demo effects/error for categories 2:n_demo_cats
  
  // Random effects
  vector[n_states] alpha_state_raw; // state random effects
  vector[n_depts] alpha_dept_raw; // department random effects
  
  // Variance parameters
  real<lower=0> sigma; // residual standard deviation
  real<lower=0> sigma_state; // state random effect SD
  real<lower=0> sigma_dept; // department random effect SD
}
transformed parameters {
  vector[n_demo_cats] u; // demographic group systematic error
  vector[n_depts] theta; // intercept + alpha_state + alpha_dept + u[n_demo_cats] for each department
  // State and department random effects
  vector[n_states] alpha_state;
  vector[n_depts] alpha_dept;
  
  // Group systematic error: reference group = 0
  // Unbiased group (per theory) is indexed *last*: u[n_demo_cats]
  u[1] = 0;
  u[2 : n_demo_cats] = u_raw;
  
  // Non-centered parameterization
  alpha_state = alpha_state_raw * sigma_state;
  alpha_dept = alpha_dept_raw * sigma_dept;
  
  // Calculate climate for each department
  for (d in 1 : n_depts) {
    theta[d] = intercept + alpha_state[dept_state[d]] + alpha_dept[d]
               + u[n_demo_cats];
  }
}
model {
  vector[N] mu;
  
  // Priors
  intercept ~ normal(-2, 10);
  u_raw ~ normal(0, 10);
  
  sigma ~ exponential(.1);
  sigma_state ~ exponential(.001);
  sigma_dept ~ exponential(.001);
  
  // Random effects
  // For non-centered parameterization, use std_normal here and multiply by sd in transformed parameters
  alpha_state_raw ~ std_normal();
  alpha_dept_raw ~ std_normal();
  
  // Expected value of individual's climate report: 
  // true climate (theta) w/ individual's demo error in place of unbiased group
  for (n in 1 : N) {
    mu[n] = intercept + alpha_state[state[n]] + alpha_dept[dept[n]]
            + u[demo[n]];
  }
  
  // Likelihood of individual's climate report
  c_rep ~ normal(mu, sigma);
}
generated quantities {
  // I'm disabling these for now, but would be good to do some posterior predictive checks
  //   vector[N] log_lik;
  //   vector[N] y_rep;
  
  //   for (n in 1 : N) {
  //     real mu_n = intercept + u[demo[n]] + alpha_state[state[n]]
  //                 + alpha_dept[dept[n]];
  //     log_lik[n] = normal_lpdf(c_rep[n] | mu_n, sigma);
  //     y_rep[n] = normal_rng(mu_n, sigma);
  //   }
}

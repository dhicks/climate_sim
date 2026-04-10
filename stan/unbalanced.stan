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
  simplex[n_demo_cats] gamma; // pop-level demographic dist w/o climate effects
  real beta_climate; // effect of climate on last demographic group
  simplex[n_demo_cats] rho; // response rates by demographic group
  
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
  matrix[n_depts, n_demo_cats] gamma_dept; // dept-level demographic dist, w/ climate effects + demographic nonresponse
  
  vector[n_demo_cats] u; // demographic group systematic error
  vector[n_depts] theta; // true climate: intercept + alpha_state + alpha_dept + u[n_demo_cats]
  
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
  
  // Department-level demographic distribution
  for (d in 1 : n_depts) {
    // Population probabilities, w/ climate effect, w/o nonresponse
    vector[n_demo_cats] zeta = rep_vector(0, n_demo_cats);
    zeta[n_demo_cats] = beta_climate * theta[d];
    vector[n_demo_cats] pop_probs = softmax(log(gamma) + zeta); // pi_l; see details in `unbalance_pop()`
    
    // Adjust for nonresponse
    vector[n_demo_cats] resp_probs = pop_probs .* rho;
    gamma_dept[d] = (resp_probs / sum(resp_probs))';
  }
}
model {
  vector[N] mu; // Expected value of individual's climate report
  
  // Priors
  gamma ~ dirichlet([6, 3.5, 0.5]');
  beta_climate ~ normal(0, 1);
  // todo: values of rho should be independent, not pooled
  rho ~ dirichlet([2, 2, 2]');
  
  intercept ~ normal(-2, 10);
  u_raw ~ normal(0, 10);
  
  // In development of simulation, sigmas for state and dept needed to be much flatter than sigma to avoid pulling in extreme values too far
  sigma ~ exponential(.1);
  sigma_state ~ exponential(.001);
  sigma_dept ~ exponential(.001);
  
  // Random effects
  // For non-centered parameterization, use std_normal here and multiply by sd in transformed parameters
  alpha_state_raw ~ std_normal();
  alpha_dept_raw ~ std_normal();
  
  // Demographic group membership
  //   demo ~ categorical(gamma);
  
  for (n in 1 : N) {
    // Demographic group membership
    demo[n] ~ categorical(gamma_dept[dept[n]]');
    
    // Expected value of individual's climate report: 
    // true climate (theta) w/ individual's demo error in place of unbiased group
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

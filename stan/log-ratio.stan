// Building off dirichlet.stan, we replace that model of dep't demographics with log ratios and normal deviates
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
  
  // Department-level sampling info
  array[n_depts] int<lower=0> n_frame; // sampling frame N
  array[n_depts] int<lower=0> n_resp; // response N
}
transformed data {
  // Field-level demographic distribution
  // for initial development, used fixed values of pi_A, pi_B, pi_C
  // TODO: estimate these
  //real pi_A = .6;
  //real pi_B = .35;
  //real pi_C = .05;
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
  
  // Missingness / demographic distributions
  simplex[n_demo_cats] pi_field; // field-level demographic distribution
  vector<lower=0, upper=1>[n_demo_cats] rho; // response rates by demographic group
  real<lower=0> tau_B; // scale of deviants in dep't demo parameters
  real<lower=0> tau_C;
  vector[n_depts] z_Bd; // standard normal deviants in dep't demo params
  vector[n_depts] z_Cd;
  
  real<lower=0> beta; // effect of climate on last demographic group
  //real theta_star; // point where climate effect goes from positive to negative
}
transformed parameters {
  //real beta = 0.5; // for testing, force beta = 0.5
  real theta_star = 0; // for testing, force theta_star = 0
  
  matrix[n_depts, n_demo_cats] gamma_dept; // dept-level demographic dist of responses
  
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
  
  // Field- and department-level demographic distribution
  // Log ratios for the department expected composition
  real mu_B = log(pi_field[2] / pi_field[1]);
  real mu_C = log(pi_field[3] / pi_field[1]);
  // Expected values for dep't composition parameters
  real mu_Bd = mu_B;
  vector[n_depts] mu_Cd;
  // Dep't composition parameters
  vector[n_depts] nu_Bd;
  vector[n_depts] nu_Cd;
  // Full (unobserved) dep't demographic distribution
  array[n_depts] simplex[n_demo_cats] pi_k;
  
  for (d in 1 : n_depts) {
    // Department expected composition
    // mu_Bd = mu_B defined above; 
    mu_Cd[d] = mu_C + beta * (theta[d] - theta_star);
    
    // Plus scaled normal deviates
    nu_Bd[d] = mu_Bd + tau_B * z_Bd[d];
    nu_Cd[d] = mu_Cd[d] + tau_C * z_Cd[d];
    
    // Put these into a softmax to get the (unobserved) dep't dist
    pi_k[d] = softmax([0, nu_Bd[d], nu_Cd[d]]');
    
    // gamma_k: Demographic distribution of responses
    vector[n_demo_cats] resp_weights = rho .* pi_k[d];
    gamma_dept[d] = (resp_weights / sum(resp_weights))';
  }
}
model {
  vector[N] mu; // Expected value of individual's climate report
  
  // Priors
  rho ~ beta(1, 1);
  
  intercept ~ normal(-2, 10);
  u_raw ~ normal(-2, 2);
  
  // In development of simulation, sigmas for state and dept needed to be much flatter than sigma to avoid pulling in extreme values too far
  sigma ~ exponential(.1);
  sigma_state ~ exponential(.001);
  sigma_dept ~ exponential(.001);
  
  // Random effects
  // For non-centered parameterization, use std_normal here and multiply by sd in transformed parameters
  alpha_state_raw ~ std_normal();
  alpha_dept_raw ~ std_normal();
  
  // Department response rate, demographic distribution, and priors
  pi_field ~ dirichlet(20 * [0.6, 0.35, 0.05]');
  tau_B ~ exponential(2);
  tau_C ~ exponential(2);
  for (d in 1 : n_depts) {
    // Standard normal deviates for demographic distribution
    z_Bd ~ std_normal();
    z_Cd ~ std_normal();
    
    // Likelihood for total responses
    n_resp[d] ~ binomial(n_frame[d], dot_product(rho, pi_k[d]));
  }
  beta ~ normal(0, 0.5);
  //theta_star ~ normal(0, 2); // probably needs a different scale w/ actual data
  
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

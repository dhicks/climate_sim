data {
  // Numbers of observations, states, departments
  int<lower=1> N;
  int<lower=1> n_states;
  int<lower=1> n_depts;
  
  // Number of demographic categories
  // Early in development we wanted this to be flexible, eg, to handle race-ethnicity; 
  // But for writing up the climate effects on demographic distributions (eg, pi_field) it's much more convenient to assume it's 3.
  // But but stan won't let us set a constant before `transformed data`. So we require it passed as data, and force it to be 3. 
  int<lower=3, upper=3> n_demo_cats;
  
  // Indices for each observation's state, dep't, and demographic group
  array[N] int<lower=1, upper=n_states> state;
  array[N] int<lower=1, upper=n_depts> dept;
  array[N] int<lower=1, upper=n_demo_cats> demo;
  
  // Survey response: report climate score
  vector[N] c_rep;
  
  // Nesting: which state each department belongs to
  array[n_depts] int<lower=1, upper=n_states> dept_state;
  
  // Department-level sampling info
  array[n_depts] int<lower=0> n_frame; // sampling frame N
  array[n_depts] int<lower=0> n_resp; // response N
}
transformed data {
  // Technically redundant due to the bounds on n_demo_cats, but I'm leaving it here to reinforce that n_demo_cats must = 3
  if (n_demo_cats != 3) {
    reject("n_demo_cats must be set to 3");
  }
}
parameters {
  // ========================
  // Contributions to climate
  // ========================
  // Overall intercept or "baseline"; alpha in the math notation
  real intercept;
  
  // Random effects (contributions to climate) for states and departments
  // The `_raw` versions are standard normals, scaled by the `sigma`s below
  vector[n_states] alpha_state_raw;
  vector[n_depts] alpha_dept_raw;
  
  // Variance/scale parameters
  real<lower=0> sigma; // residual/individual error
  real<lower=0> sigma_state; // scale of state effects
  real<lower=0> sigma_dept; // scale of department effects
  
  // ==================================
  // Demographic group systematic error
  // ==================================
  // We want to pin u[1] = 0, but that needs to happen in `transformed parameters`; 
  // u_raw is the error for categories 2:n_demo_cats
  vector[n_demo_cats - 1] u_raw;
  
  // =========================
  // Demographic distributions
  // =========================
  // pi_field (pi) is an abstracted field-level demographic distribution *without* climate effects, ie, what the field's demographics would look like without climate effects driving out TNB people. 
  // pi_dept is the department-level demographic distribution, *with* climate effects. It's modeled using pi_field in `transformed parameters`. 
  simplex[n_demo_cats] pi_field;
  // Parameters for deviations of pi_dept from pi_field
  real<lower=0> tau_B; // scale of deviations
  real<lower=0> tau_C;
  vector[n_depts] z_Bd; // standard normal deviations
  vector[n_depts] z_Cd;
  
  // Climate effects on department demographic distributions
  // beta controls the magnitude of the effect; theta_star is the point where the effect goes from positive to negative: beta * (theta[d] - theta_star)
  real<lower=0> beta;
  // For development, theta_star is pinned to 0 in `transformed parameters`
  //real theta_star; 
  
  // Response rates by demographic group
  vector<lower=0, upper=1>[n_demo_cats] rho;
}
transformed parameters {
  // Climate effects parameters
  // Set their values here for testing and development purposes
  //real beta = 0.5; // for testing, force beta = 0.5
  real theta_star = 0; // for development, force theta_star = 0
  
  // ========================
  // Contributions to climate
  // ========================
  // State and department effects, scaled from standard normals
  vector[n_states] alpha_state = alpha_state_raw * sigma_state;
  vector[n_depts] alpha_dept = alpha_dept_raw * sigma_dept;
  
  // ==================================
  // Demographic group systematic error
  // ==================================
  // The reference group for modeling fitting (cis men) is defined as having 0 error; 
  // The unbiased group (TNB) is indexed *last* (u[n_demo_cats]) and this is added to theta (climate)
  vector[n_demo_cats] u; // demographic group systematic error
  u[1] = 0;
  u[2 : n_demo_cats] = u_raw;
  
  // ==================
  // Department climate
  // ==================
  // The point of this whole exercise
  // true climate: intercept + alpha_state + alpha_dept + u[TNB]
  vector[n_depts] theta;
  for (d in 1 : n_depts) {
    theta[d] = intercept + alpha_state[dept_state[d]] + alpha_dept[d]
               + u[n_demo_cats];
  }
  
  // =================================================
  // Constructing department demographic distributions
  // =================================================
  // pi_field is the field-wide demographic dist., w/o climate effects, and declared in `parameters`
  // pi_dept is the department's demographic distribution, w/ climate effects
  array[n_depts] simplex[n_demo_cats] pi_dept;
  
  // gamma_dept is the demographic distributions of survey respondents
  matrix[n_depts, n_demo_cats] gamma_dept;
  
  // To model pi_dept in terms of pi_field, we start with log ratios and then add scaled normal deviations
  real mu_B = log(pi_field[2] / pi_field[1]);
  real mu_C = log(pi_field[3] / pi_field[1]);
  
  for (d in 1 : n_depts) {
    // Now, think of the log ratios as something like expected values for department distributions
    // Group B (cis women) not affected by TNB climate
    real mu_Bd = mu_B;
    // While group C (TNB) *is* affected by climate
    real mu_Cd = mu_C + beta * (theta[d] - theta_star);
    
    // Then add scaled normal deviations (declared in the `parameters` block)
    real nu_Bd = mu_Bd + tau_B * z_Bd[d];
    real nu_Cd = mu_Cd + tau_C * z_Cd[d];
    
    // Put these into a softmax to get the dep't dist
    // Besides being used for gamma_dept, in `model` we'll use this for the total number of responses from the department
    pi_dept[d] = softmax([0, nu_Bd, nu_Cd]');
    
    // Combine with response rates by demographic group to model the demographic distribution of the department's responses
    // In `model`, we'll treat the individual respondent's demographic group membership as sampled from gamma_dept
    vector[n_demo_cats] resp_weights = rho .* pi_dept[d];
    gamma_dept[d] = (resp_weights / sum(resp_weights))';
  }
}
model {
  // ========================
  // Contributions to climate
  // ========================
  intercept ~ normal(-2, 10);
  alpha_state_raw ~ std_normal();
  alpha_dept_raw ~ std_normal();
  u_raw ~ normal(0, 2);
  
  // NB: In development, sigmas for state and dept needed to be much flatter than sigma to avoid pulling extreme values in too much
  // The stan compiler will send up warnings about "not unit scale"
  sigma ~ exponential(.1);
  sigma_state ~ exponential(.001);
  sigma_dept ~ exponential(.001);
  
  // ======================
  // Individual-level likelihoods
  // ======================
  vector[N] mu; // Expected value of individual's climate report
  for (n in 1 : N) {
    // Likelihood of individual's demographic group membership
    demo[n] ~ categorical(gamma_dept[dept[n]]');
    
    // Expected value of individual's climate report
    mu[n] = intercept + alpha_state[state[n]] + alpha_dept[dept[n]]
            + u[demo[n]];
  }
  
  // Likelihood of individual's climate report
  c_rep ~ normal(mu, sigma);
  
  // =========================
  // Demographic distributions
  // =========================
  // Armchair prior: the field is 60% cis men, 35% cis women, 5% TNB
  // (Or would be, without climate effects. Note that this means pi_field estimates *cannot* be interpreted as estimates of the actual field demographics!)
  // The coefficient kappa (20) controls the variance of the samples, but also the modal value of the components. If kappa * alpha_i < 1, the modal value is 0 and HMC has a lot of issues exploring the joint distribution (bad E-BFMI and R-hat problems). So 20 is the smallest value and creates the least informative prior. 
  pi_field ~ dirichlet(20 * [0.6, 0.35, 0.05]');
  
  // Climate effect on demographic distribution
  beta ~ normal(0, 0.5);
  //theta_star ~ normal(0, 2); // TODO: adjust scale to actual data
  
  // Department deviations from pi_field, and their scales
  z_Bd ~ std_normal();
  z_Cd ~ std_normal();
  tau_B ~ exponential(2);
  tau_C ~ exponential(2);
  
  // Response rates by demographic group
  // beta(1,1) is flat, so just adds a constant to the likelihood, and could be omitted. But with extreme differences in response rates (eg, 10% for cis men, 90% for TNB), anything more informative pulls the estimates too close to 50%. 
  rho ~ beta(1, 1);
  
  // Likelihood for total number of responses from the department
  // Because this sits just above gamma_dept, it was very useful for untangling gamma_dept from rho and pi_dept
  for (d in 1 : n_depts) {
    n_resp[d] ~ binomial(n_frame[d], dot_product(rho, pi_dept[d]));
  }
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

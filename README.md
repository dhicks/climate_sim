This repo contains simulation code for developing Stan models for a climate survey

- `climate_sim.R`: Simulation code; constructs simulated data; fits it (sec. `Fit multilevel model: stan`); and outputs various assessments

- `stan`: Stan model source code and compiled models
    - `multilevel-ncp.stan`: multilevel model (state-department) with a non-centered parameterization
    - `unbalanced.stan`: attempts to model two types of nonresponse bias; fork of `multilevel-ncp.stan`

- `data`: Data potentially useful in constructing more realistic simulations and/or informing Stan models
    - `domains.csv`: Count of emails by institution in the sampling frame. 
        - NB top row is for `gmail.com` addresses
    - `laws.csv`: Dataset of anti-trans laws by US state
        - NB two header rows and a Grand Total row; US only

- `climate_sim.qmd`: model design notes

- `TODO.md`: things to do
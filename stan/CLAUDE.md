# Stan models

`log-ratio.stan` is the current model — it is the one `climate_sim.R` fits and the only one with full explanatory comments. The others are earlier lineage, kept for reference:

- `multilevel.stan` → `multilevel-ncp.stan`: base multilevel model, then non-centered parameterization
- `multilevel-ncp-dummies.stan`, `multilevel-indiv-u.stan`, `bias.stan`: variations on how systematic error enters; `multilevel-indiv-u.stan` documents a *failure* (individual-level error is unidentified with one observation per person)
- `unbalanced.stan` → `dirichlet.stan` → `log-ratio.stan`: successive attempts at the demographic-missingness submodel

Inline comments in these files record *why* a prior or parameterization was chosen and what broke with the alternative. Preserve that when editing — it is the accumulated record of what has already been tried, and it is the source of truth for the conventions (reference-group pinning, the hardcoded three demographic categories, non-centered parameterization, the deliberately flat hyperpriors, and the binomial that identifies `rho`).

- bugs
    -[ ] `dept_state` in `climate_sim.R` is built from an unsorted `distinct()` on a shuffled sampling frame, so states are misaligned to departments (climate_sim.R:188). Fixed in `sim_reps.R:build_data_list()`. On one replicate the misalignment costs ~10 points of coverage (.80 vs .90) and raises the high-overestimate rate from 1% to 13%.


- fake data improvements and stress-testing
        - layer a scenario grid on top of `run_rep()` in `sim_reps.R`


- bugs
    -[ ] prior on rho shouldn't be across groups (no pooling)

- lit review items
    -[ ] anything at all that can get us pop estimates of TNBGQ folks
        - esp potential regional differences we could use in a prior

- write up fake data/analytical approach so far
    -[ ] model biased climate perceptions of dominant groups
    -[ ] unbalanced samples
    -[ ] two types of "missingness"

- model improvements
    -[ ] handle dep'ts w/ no respondents
    -[ ] incorporate state law data
        - how to handle missing values for Can, UK? 

- fake data improvements and stress-testing
    -[ ] incorporate ~actual dep't size data
    -[ ] precision of estimates, coverage of 90% posterior intervals at varying (mean) response rates, extreme parameter values
    -[ ] wrap for running ~500 sims to check above
    -[ ] output on 1-7 continuous (mean of Likert) scale
        - update prior for alpha (`intercept`)
        - threshold for high overestimates
        - check for edge effects

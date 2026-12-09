Model texts of R-squared budgets compiled by BayesTools 0.5.0.9035 (commit
48862e58), before `prior_R2(gate_action = )` existed, from the cases of
`tests/testthat/helper-R2-gate-action.R`. `test-priors-R2-gate-action.R`
checks that `gate_action = "redistribute"` compiles every case bit for bit as
these texts, and that an ungated budget whose terms are all in the formula
compiles identically under either action. Do not regenerate them from a later
version: they are the fixed reference of that identity.

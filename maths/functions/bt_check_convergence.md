<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Failure and growth of the retained sample

Apply the enabled limits to the parameters selected by the model package.

| | |
| --- | --- |
| Function | `bt_check_convergence()` in [R/autofit.R](../../R/autofit.R) |
| Refers to | [`bt_chain_stats()`](bt_chain_stats.md) |
| Referred to by | [`bt_extension_draws()`](bt_extension_draws.md) |
| Name also occurs in | none |

## Model and estimand of the convergence rule

For each parameter, take the mean's Monte Carlo standard error $`e`$,
its ratio $`r`$ to the posterior SD, effective sample size $`N`$
and scale ratio $`\hat R`$ from [`bt_chain_stats()`](bt_chain_stats.md). Require

```math
e\le e_{\max},\quad r\le r_{\max},\quad N\ge N_{\min},\quad\hat R\le R_{\max}.
```

A missing enabled statistic fails for `required` parameters. A `frozen`
parameter always fails. Return the failures and the proposed ratio
`growth` of total to current draws.

## Derivation

**Step 1.** Drop disabled limits. Compare available values with the remaining
limits. Equality passes. Record each violation in `wrong`.

**Step 2.** At fixed efficiency, multiplying draws by $`g`$ multiplies ESS by
$`g`$ and divides each error by $`\sqrt g`$. Solving for $`g`$
gives these requests for ESS, absolute error and relative error in order.

```math
N_{\min}/N,\qquad(e/e_{\max})^2,\qquad(r/r_{\max})^2.
```

**Step 3.** Request two for failed $`\hat R`$, a required missing statistic
or a frozen parameter. Return the maximum of one and all requests.

## What must not change

Use failed statistics only. Growth is a planning rule. Passing these
limits does not establish convergence.

## Decisions

None recorded

## Checks

`tests/testthat/test-autofit.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bayes factors from paired evidence estimates

Compares two models for `bf()` and `bayes_factor()`.

| | |
| --- | --- |
| Function | `bf.bt_bridge_result()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`logml.bt_bridge_result()`](logml.bt_bridge_result.md) |
| Referred to by | [`as.data.frame.bt_bf_repetitions()`](as.data.frame.bt_bf_repetitions.md), [`logml.bt_bridge_result()`](logml.bt_bridge_result.md), [`post_prob.bt_bridge_result()`](post_prob.bt_bridge_result.md) |
| Name also occurs in | `.onLoad()` |

## Model and estimand of the Bayes factor

For the same observations and measure, model $`j`$ has marginal
likelihood $`Z_j=\int p(y\mid x_j,M_j)\pi_j(x_j)\,dx_j`$.
The evidence ratio in favor of the first model is $`Z_1/Z_2`$.

## Derivation

1. `.evidence_rows()` compares stored improper priors, then pairs log
   estimates in order, recycling shorter sequences with a warning.
   Numeric inputs carry no prior information. Bridge records omit
   improper laws supplied via `extra`, so an undefined ratio can pass.
2. With entries $`b_{rj}`$ in `rows`, the log ratio is
   $`b_{r1}-b_{r2}`$. Exponentiate for a linear ratio.
3. For `bf_median_based` subtract the two original log medians computed
   by [`logml.bt_bridge_result()`](logml.bt_bridge_result.md), then apply the same reporting scale.

## What must not change

Arbitrary prior constants must cancel for the same parameters on the
same scales. Prior odds do not enter. Pairing before taking medians
can change the result.

## Decisions

None recorded

## Checks

* `tests/testthat/test-evidence-api.R`
* `tests/testthat/test-jeffreys.R`
* `tests/testthat/test-maths-evidence.R`

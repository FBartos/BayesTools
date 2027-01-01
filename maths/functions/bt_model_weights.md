<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior model probabilities from log evidence

Computes the model masses used to form a posterior ensemble.

| | |
| --- | --- |
| Function | `bt_model_weights()` in [R/weighted.R](../../R/weighted.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of posterior model mass

For candidate models with relative prior weights $`a_m`$ and
$`Z_m=p(y\mid M_m)`$ on a common observation measure, Bayes' rule gives

```math
P(M_m\mid y)=a_m Z_m/\sum_k a_k Z_k.
```

## Derivation

1. Restrict to positive prior weights. Subtract the largest active
   `logml` before adding $`\log a_m`$. `.draw_normalize()` removes
   the common shift and normalizes. Exponentiate into `weight`.

## What must not change

Every positive-weight candidate needs valid evidence. Failed models
cannot silently disappear from the denominator.

## Decisions

None recorded

## Checks

* `tests/testthat/test-backend-portability.R`
* `tests/testthat/test-maths-evidence.R`

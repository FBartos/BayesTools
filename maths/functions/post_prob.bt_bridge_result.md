<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior model probabilities by repetition

Normalizes comparable evidence records for `post_prob()`.

| | |
| --- | --- |
| Function | `post_prob.bt_bridge_result()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`bf.bt_bridge_result()`](bf.bt_bridge_result.md) |
| Referred to by | none |
| Name also occurs in | `.onLoad()` |

## Model and estimand of model probabilities across repetitions

Let $`a_j`$ be prior weights and $`Z_j`$ marginal likelihoods for
the same data. The target for each proposal repetition is

```math
P(M_j\mid y)=a_j Z_j/\sum_k a_k Z_k.
```

## Derivation

1. Each numeric entry denotes a model. Each bridge record denotes one
   model across repetitions. `.evidence_rows()` aligns their log estimates
   with the same limits on improper priors as [`bf.bt_bridge_result()`](bf.bt_bridge_result.md).
2. For each row of `ll` subtract the largest active log evidence, then
   add log prior weights. Subtract the largest resulting `z` before
   exponentiating into `mass`. Both common factors cancel on division
   by the row sum.

## What must not change

Keep zero prior probabilities zero. Average neither the evidence nor
the probabilities across proposal sets.

## Decisions

None recorded

## Checks

* `tests/testthat/test-evidence-api.R`
* `tests/testthat/test-maths-evidence.R`

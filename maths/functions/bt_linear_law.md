<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian mixture prior of a contrast

Builds the branch table used by [`bt_test()`](bt_test.md).

| | |
| --- | --- |
| Function | `bt_linear_law()` in [R/linear.R](../../R/linear.R) |
| Refers to | [`.linear_states()`](dot-linear_states.md), [`bt_components()`](bt_components.md), [`bt_test()`](bt_test.md) |
| Referred to by | [`bt_linear_probability()`](bt_linear_probability.md), [`bt_test()`](bt_test.md) |
| Name also occurs in | `bt_test()` |

## Model and estimand of the Gaussian contrast prior

Within gate state $`g`$ and component choice $`k`$, take independent
$`X_j\sim N(\mu_j,\sigma_j^2)`$, allowing constants with zero variance.
The target is the law of $`T=w^\top X`$ in the selected population.

## Derivation

**Step 1.** [`.linear_states()`](dot-linear_states.md) gives $`p_g`$. Select each open or null law and
multiply by the case probability $`q_{k\mid g}`$ from [`bt_components()`](bt_components.md).

**Step 2.** Linearity gives `center` and independence removes the cross terms in `variance`.

```math
T\sim\sum_{g,k}p_g q_{k\mid g}N\left(\sum_j w_j\mu_j,\sum_j w_j^2\sigma_j^2\right).
```

Each row reports the square root of its variance.

## What must not change

Combine aliases before squaring weights. A zero SD denotes an atom.

## Decisions

None recorded

## Checks

* `tests/testthat/test-component-law.R`
* `tests/testthat/test-projection.R`
* `tests/testthat/test-term-identity.R`

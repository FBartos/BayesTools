<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood of rows as a function of effects

Evaluates the integrand of [`bt_averaged_loglik()`](bt_averaged_loglik.md) for a model family.

| | |
| --- | --- |
| Function | `bt_effect_loglik()` in [R/deleted-loglik.R](../../R/deleted-loglik.R) |
| Refers to | [`bt_averaged_loglik()`](bt_averaged_loglik.md), [`bt_deleted_loglik()`](bt_deleted_loglik.md) |
| Referred to by | none |
| Name also occurs in | `src/row-families.cpp` |

## Model and estimand of the row likelihoods

At draw $`s`$ the location of row $`i`$ is $`\eta_{is}=c_{is}+d_i^\top b`$ on the scale of the link, with the effects $`b`$. For the sum $`k`$ with the rows
$`R_k`$ the value is $`\sum_{i\in R_k}\log f(y_i\mid\eta_{is},\theta_{is})`$, with every normalizing constant.

## Derivation

1. `bt_effect_rows` in C++ computes the terms that depend on $`\eta`$ with the densities of [`bt_deleted_loglik()`](bt_deleted_loglik.md). Its vector code is for binomial
   logit, Poisson, negative binomial and Student rows with $`|\eta|`$ up to 650, 650, 300 and $`10^{100}`$. Other rows use the scalar densities.
2. A first call without effects returns the constants of each sum, which are added in R.

## What must not change

The values are log densities of the responses, not ratios.

## Decisions

None recorded

## Checks

`tests/testthat/test-averaged-loglik.R`

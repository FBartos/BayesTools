<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood of normal rows and the law of their effects

Evaluates normal rows at many SDs, for [`bt_averaged_loglik()`](bt_averaged_loglik.md) over effects on these SDs.

| | |
| --- | --- |
| Function | `bt_normal_effects()` in [R/effect-law.R](../../R/effect-law.R) |
| Refers to | [`bt_averaged_loglik()`](bt_averaged_loglik.md) |
| Referred to by | none |
| Name also occurs in | `src/effect-law.cpp`, `src/jags-target.cpp` |

## Model and estimand of normal rows

At each evaluation the rows have the residuals $`e_j=m_j^\top z+\epsilon_j`$ with $`z\sim N(0,I_r)`$ and independent
$`\epsilon_j\sim N(0,s_j^2)`$. The results are $`\log p(e)`$ without $`z`$, and the mean and variance of $`x_j=m_j^\top z`$ given $`e`$.

## Derivation

**Step 1.** $`M=I+\sum_js_j^{-2}m_jm_j^\top=LL^\top`$ is the precision of $`z`$ given $`e`$ and $`b=\sum_js_j^{-2}m_je_j`$ its linear term.

**Step 2.** The integral over $`z`$ is

```math
\log p(e)=\sum_j\log N(e_j;0,s_j^2)+\tfrac12|L^{-1}b|^2-\log|L|.
```

**Step 3.** $`x_j`$ has the mean $`(L^{-1}m_j)^\top L^{-1}b`$ and the variance $`|L^{-1}m_j|^2`$.

## What must not change

The density has all constants.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-averaged-loglik.R` compares the results with the covariance matrix of the rows.

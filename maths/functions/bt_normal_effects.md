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
\log p(e)=\sum_j\log N(e_j;m_j^\top c,s_j^2)-\tfrac12|c|^2-\log|L|,\qquad c=M^{-1}b.
```

The sums of squares are taken at the mean $`c`$ of $`z`$. Those at $`z=0`$ can be much larger than the result and cancel.
If a pivot of $`L`$ loses more than six digits, as for two effects with proportional loadings in many precise rows, `rotate()` computes $`L^\top`$ and $`L^{-1}b`$
by rotations of the rows $`(m_j,e_j)/s_j`$ into those of $`(I,0)`$, without forming $`M`$. The rotated residuals have the sum of squares $`\sum_j(e_j-m_j^\top c)^2/s_j^2+|c|^2`$.

**Step 3.** $`x_j`$ has the mean $`(L^{-1}m_j)^\top L^{-1}b`$ and the variance $`|L^{-1}m_j|^2`$.

## What must not change

The density has all constants.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-averaged-loglik.R` compares the results with the covariance matrix of the rows.

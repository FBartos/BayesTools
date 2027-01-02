<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observation likelihood in one linear predictor

Supplies the shape and proposal calculations and [`bt::reduced::GroupQuadrature::integrate()`](bt__reduced__GroupQuadrature__integrate.md).

| | |
| --- | --- |
| Function | `bt::reduced::row_log_likelihood()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::reduced::GroupQuadrature::integrate()`](bt__reduced__GroupQuadrature__integrate.md), [`bt::rows::log_density()`](bt__rows__log_density.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`bt::reduced::GroupQuadrature::integrate()`](bt__reduced__GroupQuadrature__integrate.md), [`bt::reduced::ShapeProfile::operator()`](bt__reduced__ShapeProfile__operator.md), [`bt::reduced::Surrogate::fit()`](bt__reduced__Surrogate__fit.md), [`bt::reduced::row_slopes()`](bt__reduced__row_slopes.md) |
| Name also occurs in | `src/deleted_rows.h`, `src/gaussian-nodes.cpp`, `src/group_quadrature.h`, `src/latent_rows.h`, `src/row-families.cpp` |

## Model and estimand of the predictor-dependent score

Given predictor `x`, [`bt_latent_gaussian()`](bt_latent_gaussian.md) has independent binomial
rows with `trials` $`n`$ and probability logistic or normal CDF at
$`x`$, Poisson or negative binomial rows of mean $`e^x`$, or
Student rows of location $`x`$ and scale `sd` $`s`$. Let `shape`
$`a`$ be negative binomial size or Student degrees of freedom.
Split the log density as $`C+B+\ell(x)`$. Return $`\ell`$.
`row_constant` supplies data terms $`C`$ and `row_shape` the
remaining terms $`B`$, zero unless given below.

## Derivation

**Step 1.** Binomial rows have $`C=\log\binom{n}{y}`$. In
$`y\log p+(n-y)\log(1-p)`$, substitute
$`p=e^x/(1+e^x)`$ or $`p=\Phi(x)`$:

```math
\ell_{\rm logit}=(y-n/2)x-n[|x|/2+\log(1+e^{-|x|})],
```

```math
\ell_{\rm probit}=y\log\Phi(x)+(n-y)\log\Phi(-x).
```

`log_cdf` uses the complementary error function. For $`x\le-30`$,
integration by parts in the normal tail gives
$`\Phi(x)\simeq\varphi(x)(1-r+3r^2-15r^3)/(-x)`$, $`r=x^{-2}`$.

**Step 2.** Counts have $`C=-\log(y!)`$. Poisson gives $`\ell=yx-e^x`$.
The negative binomial has variance $`e^x+e^{2x}/a`$. Writing the
odds as $`e^z=e^x/a`$ gives

```math
B=R(a,y),\qquad \ell=yz-(y+a)\log(1+e^z).
```

`log_rising` evaluates $`R(a,y)=\log\Gamma(a+y)-\log\Gamma(a)`$
as in [`bt::rows::log_density()`](bt__rows__log_density.md).

**Step 3.** Student standardization gives `z` $`=(y-x)/s`$ and Jacobian
$`1/s`$. Splitting the normalized density gives

```math
C=-\tfrac12\log\pi,\quad B=R(a/2,1/2)-\tfrac12\log a-\log s,\quad \ell=-\tfrac{a+1}{2}\log(1+z^2/a).
```

**Step 4.** `log_likelihood` sums $`\ell`$ at `base` plus `scale` times
`part`, or at `base` alone for an empty `part`.

## What must not change

Omit $`B`$ only when it cancels. Restore both terms for group scores.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `tests/testthat/test-group-loglik.R`

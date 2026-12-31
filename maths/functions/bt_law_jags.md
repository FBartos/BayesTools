<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# JAGS representation of scalar laws

Builds a direct or latent prior statement for the model compiler.

| | |
| --- | --- |
| Function | `bt_law_jags()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`.beta_logit_code()`](dot-beta_logit_code.md), [`.correlation_law()`](dot-correlation_law.md), [`.moment_density()`](dot-moment_density.md), [`bt_log_density()`](bt_log_density.md), [`prior()`](prior.md), [`prior_jeffreys()`](prior_jeffreys.md) |
| Referred to by | [`.auxiliary_statements()`](dot-auxiliary_statements.md), [`.compile_model()`](dot-compile_model.md), [`.moment_density()`](dot-moment_density.md), [`bt_initial()`](bt_initial.md), [`bt_mixture()`](bt_mixture.md), [`prior()`](prior.md) |
| Name also occurs in | `.auxiliary_statements()`, `.budget_plan()`, `.compile_model()`, `.mixture_code()`, `.structured_plan()` |

## Model and estimand of the law of a reported node

The marginal distribution of `node` must equal [`prior()`](prior.md) on its
effective interval. A latent construction must integrate to the
same density as [`bt_log_density()`](bt_log_density.md) in physical coordinates.

## Derivation

**Step 1.** `lo` and `hi` omit natural bounds. `.law_statement()` adds
`T(lo,hi)` for the remaining limits. Normal and lognormal use
`dnorm` and `dlnorm` with mean and inverse squared SD on the
corresponding scale. Matching $`z^2=(x-m)^2/s^2`$ in `dt`
gives precision $`s^{-2}`$ for Student and Cauchy (`df` one).
`ddexp` takes rate $`1/s`$ since the exponent is $`-|x-m|/s`$.

**Step 2.** `dgamma` takes shape and rate, `dexp` rate and `dbeta` the two
shapes. `dunif` takes the intersected limits directly. A point is
an assignment. The flat, reciprocal and Gamma-shape kernels of
[`prior_jeffreys()`](prior_jeffreys.md) use `dbtflat`, `dbtreciprocal`, `dbtgammashape`
with arbitrary factor one.

**Step 3.** For inverse gamma and inverse chi sample the Gamma variable
$`G=X^{-c}`$ from [`prior()`](prior.md) with $`c=1,2`$ respectively.
The bounds become $`[U^{-c},L^{-c}]`$ and `node` is
$`G^{-1/c}`$. For beta prime let independent unit-rate Gammas
$`A,B`$ have shapes $`a,b`$. Their ratio is the odds of
$`A/(A+B)`$. Hence

```math
R=(A/a)/(B/b)\sim F_{2a,2b},\qquad X=(sa/b)R.
```

`df` generates `ratio` with bounds divided by `unit` $`=sa/b`$.

**Step 4.** [`.moment_density()`](dot-moment_density.md) gives the truncated Gamma and sign construction.
A correlation transforms its primitive as in [`.correlation_law()`](dot-correlation_law.md).
The compiler can also choose [`.beta_logit_code()`](dot-beta_logit_code.md) for a Beta variable.

## What must not change

Transform bounds along with the variable. The deterministic map already
induces the physical Jacobian. Adding it to the latent prior changes the law.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-jeffreys.R`

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Priors that fit the contrasts of a term

`.check_term_priors()` screens term declarations in `bt_expand_priors()` and
[`bt_regression()`](bt_regression.md).

| | |
| --- | --- |
| Function | `.check_term_priors()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_regression()`](bt_regression.md) |
| Referred to by | [`bt_factor_contrasts()`](bt_factor_contrasts.md) |
| Name also occurs in | `.expand_priors()`, `bt_regression()` |

## Model and estimand of the contrast rule

The prior of the level effects $`B\beta`$ must not depend on the order of the
levels. The centered basis $`B`$ is one of many bases of the same space, so
the law of $`\beta`$ has to be invariant to every orthogonal change
$`B\mapsto BQ`$.

## Derivation

1. $`\|Q\beta\|^2=\|\beta\|^2`$ and $`|\det Q|=1`$. An isotropic normal, a
   common scale mixture of it (`mt`, `mcauchy`, regularized laws), a point at
   zero and a flat law are thus invariant. Independent copies of another
   scalar law are not (Maxwell's characterization).
2. The columns of an interaction are products of the columns of its axes. A change of
   the basis of one centered axis is an orthogonal change of all
   product columns, so one centered factor is enough to require a joint law.
3. Treatment and independent coefficients belong to one level each. They have
   a law of one coefficient. An ordered law imposes an order and needs a
   term without centered factors, for which only a point at zero is accepted.

## What must not change

The rule holds for every term and for factors with two levels. A prior that does
not fit the contrasts is refused and never converted.
`bt_expand_priors()` and [`bt_regression()`](bt_regression.md) check every law that is stated for
a term. The conditional laws of [`bt_r2_coefficients()`](bt_r2_coefficients.md) carry an attribute
that exempts them, because a variance budget has its own contrasts. In
[`bt_regression()`](bt_regression.md) a scalar law under the ID of a coefficient is not checked.
After predictors are joined, a term with one coefficient can have its ID as name.

## Decisions

`2026-10-31-centered-contrasts-have-a-fixed-basis`,
`2027-01-01-contrasts-decide-the-prior-family`,
`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-structured-laws.R`.

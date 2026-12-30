<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent prior draws

Simulates a proper scalar law or mixture for prior calculations.

| | |
| --- | --- |
| Function | `bt_rng()` in [R/laws.R](../../R/laws.R) |
| Uses | [`.law_context()`](dot-law_context.md), `.law_error()`, `.law_scalar()`, [`bt_quantile()`](bt_quantile.md) |
| Used by | [`.conditional_priors()`](dot-conditional_priors.md), `.r2_share_draws()`, `.structured_simulation()`, [`bt_r2_law()`](bt_r2_law.md) |

## Model and estimand of prior simulation

Generate `n` independent draws from the declared law including truncation.

## Derivation

1. For uniform $`U`$ on $`(0,1)`$, $`P(Q(U)\le x)=P(U\le F(x))=F(x)`$.
   Pass `runif` draws to [`bt_quantile()`](bt_quantile.md). A point is constant.
2. For a mixture sample `choice` with replacement using `probability`,
   then draw from each selected law at its original positions.
   Total probability gives $`\sum_j\pi_j F_j(x)`$.

## What must not change

Choose a component afresh per draw. Keep the declared point mass.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-component-law.R`

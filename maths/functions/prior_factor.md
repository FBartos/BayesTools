<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint law of a factor term

Declares coefficient coordinates for the regression design and structured draws.

| | |
| --- | --- |
| Function | `prior_factor()` in [R/laws.R](../../R/laws.R) |
| Refers to | none |
| Referred to by | [`bt_rescale()`](bt_rescale.md) |
| Name also occurs in | none |

## Model and estimand of a contrast of factor coefficients

In a fixed contrast basis let $`b`$ be the coefficient vector and
$`w^\top b`$ a level contrast. Centered codings allow untruncated
zero-centered Gaussian or joint Student laws (including Cauchy),
a zero point or the improper flat kernel. Other codings use independent
scalar coordinates. The joint Student prior gives
$`w^\top b\sim t_\nu(0,s\|w\|_2)`$ for nonzero $`w`$.

## Derivation

1. For the centered Gaussian, $`b=sZ`$ with $`Z\sim N(0,I)`$,
   so $`w^\top Z\sim N(0,w^\top w)`$. A zero point fixes the vector.
2. For `joint`, draw one independent $`V\sim\chi^2_\nu`$.
   Then $`S=s\sqrt{\nu/V}`$ has `invchi` law since
   $`S^{-2}=V/(\nu s^2)`$. The ridge declaration sets $`b=SZ`$.
   Dividing the projected normal by $`\sqrt{V/\nu}`$ proves the
   Student result. `factor_law` records the single-coordinate marginal.
3. `mcauchy` sets `df` to one. The joint Student density depends only on
   the length of $`b`$, so rotations within a centered basis preserve it.

## What must not change

Share the scale across the whole term, including interactions. Separate
Student draws have the same marginals but change general contrasts.

## Decisions

`2027-01-01-contrasts-decide-the-prior-family`

## Checks

`tests/testthat/test-structured-laws.R`, `tests/testthat/test-joint-design.R`

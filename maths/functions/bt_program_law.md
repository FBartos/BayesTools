<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a derived multiple of a positive coordinate

Computes densities and probabilities for shares of a scale in a model program.

| | |
| --- | --- |
| Function | `bt_program_law()` in [R/prior-draws.R](../../R/prior-draws.R) |
| Refers to | [`bt_law_probability()`](bt_law_probability.md), [`bt_prior_draws()`](bt_prior_draws.md) |
| Referred to by | [`bt_prior_draws()`](bt_prior_draws.md) |
| Name also occurs in | none |

## Model and estimand of a scaled prior coordinate

Condition on all `open` gates. Let $`X`$ have the continuous positive
source law, independent of the remaining inputs on its open branch.
Write the quantity as $`T=MX`$ with nonnegative $`M`$ including
`scale` and the source gate. A closed source gives $`M=0`$.
Estimate the continuous density, strict tails and mass at $`t`$.

## Derivation

1. Evaluate the program on [`bt_prior_draws()`](bt_prior_draws.md) with the source and its
   aliases set to one. Check three more values for proportionality. On the $`n`$
   selected rows let $`m_i`$ be the resulting scaled multiples.
   Substitute fixed prior quantiles with `.hold_draws()`. Let $`z`$
   be the fraction zero at the first probe and $`r`$ the fraction
   zero in the sample but positive at that probe.
2. For $`m_i>0`$, [`bt_law_probability()`](bt_law_probability.md) gives the conditional tails
   at $`t/m_i`$ and the inverse derivative gives height
   $`h_i=f_X(t/m_i)/m_i`$. Sum each over positive rows and divide
   by $`n`$. Add $`(z+r)1_{t>0}`$ below and
   $`z1_{t<0}+r1_{t\leq 0}`$ above. The atom is $`z1_{t=0}`$.
   When a share vanishes on part of a continuous input range, the
   probe can miss zeros or count positive rows twice.
3. Pad heights with zeros. Report their sample SD divided by
   $`\sqrt n`$, an independent-row approximation despite stratification.
   At zero with $`0<f_X(0)<\infty`$, finite variance requires
   $`E[M^{-2}1_{M>0}]<\infty`$. For $`M`$ proportional to
   $`p^\gamma`$ near tail probability zero, integrating
   $`p^{-2\gamma}`$ requires $`\gamma<1/2`$.
4. For varying shares the zero screen requires $`r=0`$, finite
   log source height and tail powers estimated at two quantiles no
   greater than 0.51, so it can report finite errors at infinite variance.
   Agreement of both fixed probes in every row bypasses the screen,
   retaining even zero or infinite heights (undefined error for infinity).

## What must not change

Retain the full conditional denominator, the inverse multiplier and the zero atom. A tail probe cannot prove finite variance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-draws.R`

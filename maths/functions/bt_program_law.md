<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a derived multiple of a positive coordinate

Computes densities and probabilities for shares of a scale in a model program.

| | |
| --- | --- |
| Function | `bt_program_law()` in [R/prior-draws.R](../../R/prior-draws.R) |
| Uses | `.hold_draws()`, `.law_scalar()`, `.model_stop()`, [`bt_law_probability()`](bt_law_probability.md), [`bt_log_density()`](bt_log_density.md), [`bt_prior_draws()`](bt_prior_draws.md), `bt_program_values()` |
| Used by | none |

## Model and estimand of a scaled prior coordinate

Condition on all `open` gates. Let $`X`$ have the continuous positive
source law, independent of the remaining inputs on its open branch.
Write the quantity as $`T=MX`$ with nonnegative $`M`$ including
`scale` and the source gate. A closed source gives $`M=0`$.
Estimate the continuous density, strict tails and mass at $`t`$.

## Derivation

**Step 1.** Evaluate the program on [`bt_prior_draws()`](bt_prior_draws.md) with the source and its
aliases set to one. Check proportionality at three more values.
`.hold_draws()` substitutes prior quantiles to distinguish structural
zeros (`zero`) from positive shares rounded to zero (`tiny`).

**Step 2.** On the $`n`$ selected rows, integrate out $`X`$ analytically
by [`bt_law_probability()`](bt_law_probability.md). For $`m_i>0`$, set
$`h_i=f_X(t/m_i)/m_i`$ by the inverse derivative. Otherwise set
$`h_i=0`$. With $`p_0=P(M=0)`$ the estimates use

```math
\widehat f_T(t)=\frac{\sum_i h_i}{n},\qquad \widehat P(T<t)=\widehat p_0 1_{t>0}+\frac1n\sum_{m_i>0}F_X(t/m_i).
```

Reverse the inequality and use the survival function for the upper
tail. Only structural zeros count at zero. Rounded positive multiples
count above zero and below any positive threshold.

**Step 3.** Report the sample SD of all `height` contributions including zeros,
divided by $`\sqrt n`$, as a Monte Carlo error estimate.
At zero, for positive finite $`f_X(0)`$, finite variance requires
$`E[M^{-2}1_{M>0}]<\infty`$. If a multiplier behaves as
$`p^\gamma`$ near tail probability zero, this requires
$`\int_0^\epsilon p^{-2\gamma}dp<\infty`$, hence $`\gamma<1/2`$.
`power` estimates this exponent from two tail quantiles. The
numerical screen `resolved` uses a cutoff of 0.51 for varying shares.

## What must not change

Retain the full conditional denominator, the inverse multiplier and the zero atom. A tail probe cannot prove finite variance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-draws.R`

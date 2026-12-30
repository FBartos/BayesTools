<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Rao-Blackwell estimate of posterior inclusion odds

Integrates regression coefficients and compares the two states of
each supported gate, even if the chain visited only one state.

| | |
| --- | --- |
| Function | `bt_gaussian_inclusion()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Uses | [`.configuration_laws()`](dot-configuration_laws.md), `.gated_multiplier()`, `.ordinate_model()`, `.ordinate_multipliers()`, [`bt_mean_mcse()`](bt_mean_mcse.md), `bt_sample_info()`, `bt_with_seed()` |
| Used by | none |

## Model and estimand of posterior inclusion odds

For the fitted Gaussian or conditionally Gaussian regression let
$`G_j`$ select the prior of term $`j`$. With likelihood and all
other priors as fitted, estimate

```math
\log P(G_j=1\mid y)-\log P(G_j=0\mid y).
```

This concerns the term's own gate even when a total gate is closed.

## Derivation

**Step 1.** Set only gate $`j`$ in each pair of rows of `open`. Given all
retained states and scales in draw $`i`$, [`.configuration_laws()`](dot-configuration_laws.md)
supplies integrated likelihood times prior weight for both sides.
Their log difference `ratio` is $`r_i=\log(B_{i1}/B_{i0})`$.

**Step 2.** Normalizing the pair gives conditional probabilities
$`p_i^\pm=1/(1+\exp(\mp r_i))`$. By total expectation average
each side on the probability scale. `sides` uses log sums to give

```math
\widehat{\ell}=\log\bar p^+-\log\bar p^-.
```

**Step 3.** The first-order error of log odds is the relative error of odds.
Apply [`bt_mean_mcse()`](bt_mean_mcse.md) to
$`p_i^+/\bar p^+-p_i^-/\bar p^-`$, retaining covariance.
The maximum share is $`\max_{i,\pm}p_i^\pm/\sum_k p_k^\pm`$
with the sum for the same side. Compare log odds at full and
half node counts by absolute difference for separate priors.

## What must not change

Keep other gates at their drawn values. Both laws must be covered.
Return missing odds for indeterminate ratios or an impossible side in
every draw. An unvisited state alone is insufficient to exclude it.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-t10.R` and `tests/testthat/test-gaussian-ordinate.R`

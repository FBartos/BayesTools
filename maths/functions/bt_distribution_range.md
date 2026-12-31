<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quantiles for a display window

Provides central windows to `bt_law_range()` and posterior plots.

| | |
| --- | --- |
| Function | `bt_distribution_range()` in [R/plot-axes.R](../../R/plot-axes.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `bt_law_range()`, `bt_resolve_layout()` |

## Model and estimand of central coverage before tail capping

For coverage $`c`$ let $`\alpha=(1-c)/2`$. Compute the continuous
quantiles at $`\alpha,1/4,1/2,3/4,1-\alpha`$. Include the declared
atoms separately. Sample interpolation is Not stated in the help.
Explicit weights use the empirical inverse, even for equal weights.
Unweighted draws use type 7.

## Derivation

**Step 1.** `q_fn` supplies the five values directly. Otherwise exclude `atom_mask`
rows. With weights, sort the remaining positive-weight values and
take the first reaching $`\sum_{i\le j}w_i/\sum_i w_i\ge p`$.
Without weights interpolate adjacent order statistics at
$`1+(n-1)p`$ (type 7).

**Step 2.** With `q5` quartiles $`l,m,u`$ and `tail_iqr` $`t`$, intersect
the outer quantile interval and support with

```math
[m-t(m-l),\ m+t(u-m)].
```

Omit a one-sided cap for a zero half-width. A gap to a finite
endpoint within two percent of the expanded span closes to it.

**Step 3.** Enclose the continuous window and all atoms, padding a degenerate
range when needed. `bt_law_range()` encloses component windows
separately for mixtures and uses `factor_law` for a Student term.

## What must not change

Capping changes visible coverage. Mixture windows retain even rare
components. No repeated sample value can declare an atom.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`

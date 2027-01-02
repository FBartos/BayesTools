<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated regression scores for the Gaussian branches

Enumerates the masks of the free location gates at one variance mask.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::cells()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md), [`bt::GaussianAverage::row_quadratic()`](bt__GaussianAverage__row_quadratic.md) |
| Referred to by | [`bt::Cell::backsolve()`](bt__Cell__backsolve.md), [`bt::GaussianAverage::coefficients()`](bt__GaussianAverage__coefficients.md), [`bt::GaussianAverage::row_quadratic()`](bt__GaussianAverage__row_quadratic.md), [`bt::GaussianAverage::update()`](bt__GaussianAverage__update.md) |
| Name also occurs in | `.bridge_declared_states()`, `.bt_normalize_cells()`, `.bt_table_to_df_one()`, `.budget_partition()`, `.gate_open_cells()`, `.gate_table_mass()`, `.ordinate_integrate()`, `.region_expression()`, `.sampler_budget()`, `.sampler_normal()`, `bt_coefficients()`, `bt_covariance()`, `bt_format_cell()`, `bt_format_table()`, `bt_gate_draws()`, `bt_gate_prior()`, `bt_gaussian_sampler()`, `bt_grid_cells()`, `bt_r2_budget()`, `bt_random_coefficients()`, `bt_resolve_cell()`, `bt_structured_draws()`, `bt_table()`, `bt_table_cells()`, `bt_table_subset()`, `bt_term_cells()`, `rbind.bt_table()`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the gate scores

Given `on`, scales and slope precisions `lambda`, use the marginal
rows of [`GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md) with precision $`W`$. Let $`X`$
contain the active columns with normal prior precision $`D`$. For a
slope column $`z`$, integrate the active coefficients at each slope.

## Derivation

**Step 1.** Take `state` from [`GaussianAverage::row_quadratic()`](bt__GaussianAverage__row_quadratic.md). Factor
$`LL^\top=D+X^\top W X`$ and set `h` to $`L^{-1}X^\top W y`$.
Completing the square gives the log mass at slope zero,

```math
\tfrac12(\log|W|-y^\top W y+\log|D|+\|h\|^2)-\sum_j\log L_{jj}.
```

**Step 2.** For `v` equal to $`L^{-1}X^\top W z`$, substitute $`y-zs`$.
The linear score and total precision of slope $`s`$ are

```math
S=z^\top W y-v^\top h,\qquad I=\lambda+z^\top Wz-v^\top v.
```

**Step 3.** When subtraction nearly cancels, solve $`b=L^{-\top}v`$,
$`g=L^{-\top}h`$. Expanding the residual products and using the
two normal equations gives the same quantities,

```math
S=(z-Xb)^\top W(y-Xg)+b^\top Dg,\quad I=\lambda+(z-Xb)^\top W(z-Xb)+b^\top Db.
```

**Step 4.** Store `sd` equal to $`1/\sqrt I`$ and `t` equal to $`S/\sqrt I`$
for each slope separately.

## What must not change

Keep the prior products in both residual formulas. Vary shared indicators as units and retain `fixed`.

## Decisions

None recorded

## Checks

`maths/checks/gaussian-average.py` checks the determinant and quadratic.
RoBMA's `tests/testthat/test-gaussian-average.R` checks a shared factor in a six-switch draw.

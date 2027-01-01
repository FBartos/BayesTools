<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior coordinates and Dirichlet shares

Builds the gates and partitions used by [`bt_variance_allocation()`](bt_variance_allocation.md) and [`bt_r2_budget()`](bt_r2_budget.md).

| | |
| --- | --- |
| Function | `bt_program()` in [R/program.R](../../R/program.R) |
| Refers to | [`bt_gate_prior()`](bt_gate_prior.md), [`bt_r2_budget()`](bt_r2_budget.md), [`bt_variance_allocation()`](bt_variance_allocation.md) |
| Referred to by | [`bt::budget::refresh_closed()`](bt__budget__refresh_closed.md), [`bt::orbit_proposal()`](bt__orbit_proposal.md), [`bt_correlation_factor()`](bt_correlation_factor.md), [`bt_covariance()`](bt_covariance.md), [`bt_total_budget()`](bt_total_budget.md), [`bt_variance_allocation()`](bt_variance_allocation.md) |
| Name also occurs in | `.budget_plan()`, `bt_correlation_factor()`, `bt_gaussian_sampler()`, `bt_r2_budget()`, `bt_variance_allocation()`, `src/budget_sweep.h`, `src/orbit.h` |

## Model and estimand of a gated coordinate and a partition

A primitive with reference probability $`p`$ and active law $`F`$ has
independent reference law $`(1-p)\delta_0+pF`$. Under [`bt_gate_prior()`](bt_gate_prior.md)
replace $`p`$ by the raw gate marginal for the primitive and by the
effective marginal for an effect masked by the total.
For a split with $`K`$ children and concentrations
$`\alpha_j`$, let $`A=\sum_j\alpha_j`$. The target on the first $`K-1`$
fractions, with $`s_K=1-\sum_{j<K}s_j`$, is

```math
f(s)=\frac{\Gamma(A)}{\prod_j\Gamma(\alpha_j)}\prod_j s_j^{\alpha_j-1},\qquad s_j>0.
```

One child receives one. Derived quantities are deterministic functions
of the same draw of all primitives.

## Derivation

**Step 1.** `primitive` assigns weights $`p,1-p`$ to the active and zero laws,
fixing the appropriate branch at either endpoint.

**Step 2.** `partition` can take independent unit-rate Gamma amounts `parts`
with densities $`x_j^{\alpha_j-1}e^{-x_j}/\Gamma(\alpha_j)`$.
Set $`x_j=t s_j`$. The Jacobian $`t^{K-1}`$ gives joint density
$`f(s)t^{A-1}e^{-t}/\Gamma(A)`$. Dividing by `total` thus removes
an independent Gamma variable. Sparse partitions use this route.

**Step 3.** Alternatively write $`s_j=h_j u_j`$ with `remainder` $`h_1=1`$,
$`h_{j+1}=h_j(1-u_j)`$. The triangular Jacobian is $`\prod_{j<K}h_j`$.
Substitution in $`f`$ gives independent `ratio` densities

```math
\prod_{j<K}\frac{u_j^{\alpha_j-1}(1-u_j)^{A_{j+1}-1}}{\mathrm B(\alpha_j,A_{j+1})},\qquad A_j=\sum_{i=j}^K\alpha_i.
```

**Step 4.** `define` records each scalar function. `bt_program_code()` emits the
assignments and `bt_program_values()` evaluates them in that order
on each row, repeating constants. Neither adds a density.

## What must not change

Only the primitive coordinates receive priors. Keep all children of a
split on one simplex and all uses of a coordinate on the same draw.

## Decisions

None recorded

## Checks

* `tests/testthat/test-allocation.R`
* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-maths-allocation.R`

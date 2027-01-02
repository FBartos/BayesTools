<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal component of a negative log gamma error

Used by [`bt::reduced::RowLaw::arrivals()`](bt__reduced__RowLaw__arrivals.md) for Poisson augmentation
following Fruehwirth-Schnatter and colleagues (2009).

| | |
| --- | --- |
| Function | `bt::log_gamma::Mixture::draw()` in [src/log_gamma_mixture.h](../../src/log_gamma_mixture.h) |
| Refers to | [`bt::reduced::RowLaw::arrivals()`](bt__reduced__RowLaw__arrivals.md) |
| Referred to by | [`bt::reduced::RowLaw::arrivals()`](bt__reduced__RowLaw__arrivals.md) |
| Name also occurs in | `.further_peaks()`, `.lattice_average()`, `.lattice_shift()`, `.line_average()`, `.line_peaks()`, `.line_sums()`, `bt_averaged_loglik()`, `bt_effect_loglik()`, `bt_normal_effects()`, `src/bt_covariance_factors.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the conditional mixture label

Before conditioning on the count, the scaled waiting time
$`G=\lambda T`$ has law $`\Gamma(a,1)`$ with shape $`a`$
equal to the positive artificial count for the last arrival or one
for the gap to the next arrival.
For the error $`e=-\log G`$, approximate its density by
$`\sum_j p_j N(e;\mu_j,s_j^2)`$. Draw the component given $`e`$.

## Derivation

**Step 1.** Substitution $`G=\exp(-e)`$ has absolute Jacobian $`\exp(-e)`$:

```math
f(e)=\exp[-ae-\exp(-e)]/\Gamma(a).
```

The first two derivatives at zero of
$`\log E[e^{te}]=\log\Gamma(a-t)-\log\Gamma(a)`$
give `center` $`=-\psi(a)`$ and `variance` $`=\psi_1(a)`$.
`Mixture` recurs to argument at least 12 using
$`\psi(a+1)=\psi(a)+1/a`$ and
$`\psi_1(a+1)=\psi_1(a)-1/a^2`$, then uses asymptotic series.

**Step 2.** Table index zero denotes the gap. Indices 1 through 19 give
count-specific standardized means and SDs with their weights.
From 20, evaluate polynomials in $`\sqrt{20/a}`$ for log
weights, means and log SDs. Normalize weights and undo the
standardization by multiplying by `sd` and adding `center` to means.

**Step 3.** Bayes' rule cancels $`1/\sqrt{2\pi}`$ but retains $`1/s_j`$.
With `constant` $`=\log p_j-\log s_j`$ and `precision`
$`=s_j^{-2}`$, compute

```math
v_j=\log p_j-\log s_j-(e-\mu_j)^2/(2s_j^2),\qquad P(j\mid e)=\frac{\exp(v_j-\max v)}{\sum_k\exp(v_k-\max v)}.
```

`u` selects an interval of the corresponding unnormalized lengths.

## What must not change

Keep the gap table distinct from the shape-one last arrival table.
The zero-count score grid starts at mean $`10^{-5}`$. These checks
establish neither a uniform score bound nor a posterior error bound.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `maths/checks/row-identities.wl`

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal likelihood over a union of model states

Fits a mixture proposal for `bt_bridge()` or sums an entirely discrete model.

| | |
| --- | --- |
| Function | `.bridge_product_estimate()` in [R/bridge-product.R](../../R/bridge-product.R) |
| Uses | `.bind_bridge_callback()`, [`.bridge_declared_states()`](dot-bridge_declared_states.md), [`.bridge_discrete_diagnostics()`](dot-bridge_discrete_diagnostics.md), [`.bridge_discrete_partition()`](dot-bridge_discrete_partition.md), `.bridge_error()`, [`.bridge_forward()`](dot-bridge_forward.md), `.bridge_inspect_declared_state()`, `.bridge_integrand()`, `.bridge_is_all_point_model()`, `.bridge_repetitions()`, `.bridge_restore_rng()`, [`.bridge_scores()`](dot-bridge_scores.md), [`.bridge_solve()`](dot-bridge_solve.md), [`.bridge_space()`](dot-bridge_space.md), `.bridge_split()`, [`.bridge_state_binding()`](dot-bridge_state_binding.md), `.bridge_unwhiten()`, `.bridge_validate_discrete()`, `.bridge_whiten()`, `.bridge_workers()`, `.draw_integer()`, [`.law_context()`](dot-law_context.md), `bt_sample_info()` |
| Used by | `bt_bridge()` |

## Model and estimand of product-space evidence

Let $`\pi_m`$ be the mass from [`.bridge_discrete_partition()`](dot-bridge_discrete_partition.md) and
$`f_m(x)=L_m(y\mid x)\pi(x\mid m)`$ the joint density within state
$`m`$ on its active coordinates. Integrate with counting measure over
states and the appropriate volume measure within each state.

```math
Z=\sum_m\pi_m Z_m,\qquad Z_m=\int f_m(x)\,dx,\qquad p(m,x\mid y)=\pi_m f_m(x)/Z.
```

## Derivation

**Step 1.** If all enumerated states are points, $`Z_m`$ is the likelihood at
the bound constants. For `log_terms` $`t_m=\log\pi_m+\log Z_m`$ and
$`a=\max_m t_m`$, return $`a+\log\sum_m e^{t_m-a}`$, even for
states absent from the sample.

**Step 2.** Otherwise fit [`.bridge_space()`](dot-bridge_space.md) by training state. Keep points and
successful continuous fits with at least $`\max(d_m+2,4)`$ rows
in dimension $`d_m`$. For this set $`S`$ use training counts
$`n_m`$ to form `r_vec` and proposal

```math
r_m=n_m/\sum_{k\in S}n_k,\qquad q(m,w)=r_m\phi_{d_m}(w),\quad m\in S.
```

**Step 3.** In both samples add $`\log\pi_m-\log r_m`$ to [`.bridge_scores()`](dot-bridge_scores.md).
In zero dimensions use $`\log Z_m`$ for the within-state score.
Outside $`S`$, $`q=0`$. Keep those held-out rows with
`post_covered` false. The common integral in `solve_bridge_core()`
then cancels on the overlap while the posterior still normalizes by
the full $`Z`$.

**Step 4.** Draw as many proposals as held-out rows per repetition. Reuse the
posterior scores and take the median log estimate `est_med`.

**Step 5.** Audit states never visited in either split. Within the enumeration
limit (4096 for recognized point models, 256 otherwise), sum their
masses using point likelihoods or available exact conditional evidences.
Require $`\sum_{m\ \mathrm{unvisited}}\pi_m Z_m < 10^{-6}\exp(\mathrm{est\_med})`$.
Unresolved bindings fail. Above budget require a finite declared
count matching the visited count. Also require adequate mixing from
[`.bridge_discrete_diagnostics()`](dot-bridge_discrete_diagnostics.md).

## What must not change

The audit can veto use. Its evidence terms are never added to the sampled
estimate. Training coverage, visitation and prior support are distinct.

## Decisions

None recorded

## Checks

* `tests/testthat/test-product-space-bridge.R`
* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-astra-final-fixes.R`
* `tests/testthat/test-maths-t7.R`

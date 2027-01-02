<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Update of the latent rows and their shape

Advances one chain for [`bt_latent_gaussian()`](bt_latent_gaussian.md) when its row variables
have their own sampler.

| | |
| --- | --- |
| Function | `LatentSampler::update()` in [src/gaussian-nodes.cpp](../../src/gaussian-nodes.cpp) |
| Refers to | [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the latent update

Condition on the regression parameters, loadings and scale $`s`$.
As in `man/bt_latent_gaussian.Rd`, innovations $`z\sim N(0,I)`$
give predictor $`\eta=o+X\beta+sZA z`$. Given this predictor and
shape $`a`$, the independent rows have the declared binomial,
Poisson, negative binomial or Student likelihoods $`f_i`$.
For an augmentation $`\lambda`$ with joint row densities $`g_i`$
integrating to $`f_i`$, the intended invariant density of the stored
state is proportional to

```math
\pi(v)\int \varphi(z)\prod_i g_i(y_i,\lambda_i\mid\eta_i,a(v),s)\,dz.
```

Here $`v`$ is the prior coordinate determining the shape, omitted
for fixed or absent shape. The approximation limits of the row draws
apply to this target.

## Derivation

**Step 1.** `draw_effects()` samples `effects` given the old `plan` using the
score in [`bt_latent_gaussian()`](bt_latent_gaussian.md). This restores the joint law of
$`(z,v,\lambda)`$. [`linear_predictor()`](bt__reduced__linear_predictor.md) forms `eta`.

**Step 2.** Discard the old rows. Integrating out $`\lambda`$ leaves
$`\pi(v)\prod_i f_i(y_i\mid\eta_i,a(v),s)`$ at fixed $`z`$.
`step_` makes a slice update with this invariant density. For a
coordinate with nonnegative lower support set $`v=e^t`$, so the
log target in $`t`$ is

```math
\log\pi(e^t)+t+\sum_i\log f_i(y_i\mid\eta_i,a(e^t),s).
```

For a negative lower bound use $`v=t`$ with no log Jacobian.
Reject coordinates outside the open support or giving nonpositive
or nonfinite $`a(v)`$. Skip this step for fixed or absent shape.

**Step 3.** `law_.draw` regenerates the latent variables given `eta` and the
updated shape. Multiplying the marginal by this conditional restores
the joint density for exact row draws. `view_` retains the weights,
linear terms and any updated coordinate in `value`. Discarding the
temporary innovations gives the marginal in the definition.

## What must not change

* Refresh the rows after the shape step, even when the shape stays put.
* Keep the temporary draw separate from the reported innovations.
  Approximate row laws do not imply exact posterior invariance.

## Decisions

None recorded

## Checks

* Row and panel identities in `maths/checks/gaussian-scores.wl`
* Posterior comparisons in `tests/testthat/test-latent-sampler.R`

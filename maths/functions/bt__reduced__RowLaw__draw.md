<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian augmentation given a predictor

Refreshes the latent rows of [`bt_latent_gaussian()`](bt_latent_gaussian.md) for joint sampling
and conditional ordinates.

| | |
| --- | --- |
| Function | `bt::reduced::RowLaw::draw()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::polya::draw()`](bt__polya__draw.md), [`bt::reduced::RowLaw::arrivals()`](bt__reduced__RowLaw__arrivals.md), [`bt::reduced::truncated_sum()`](bt__reduced__truncated_sum.md), [`bt::reduced::weigh()`](bt__reduced__weigh.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`bt::polya::draw()`](bt__polya__draw.md), [`bt::reduced::RowLaw::arrivals()`](bt__reduced__RowLaw__arrivals.md), [`bt::reduced::truncated_sum()`](bt__reduced__truncated_sum.md), [`bt_row_draws()`](bt_row_draws.md) |
| Name also occurs in | `.further_peaks()`, `.lattice_average()`, `.lattice_shift()`, `.line_average()`, `.line_peaks()`, `.line_sums()`, `bt_averaged_loglik()`, `bt_effect_loglik()`, `bt_normal_effects()`, `src/bt_covariance_factors.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the auxiliary update

Given responses, current predictors `eta` $`x`$, scale `sd` $`s`$
and shape $`a`$, sample independent row auxiliaries from their
conditional laws. For each discrete row the complete likelihood as
a function of a candidate predictor $`v`$ is proportional to
$`\exp(kv-wv^2/2)`$. Student rows use
$`s^{-1}\exp[-w(y-v)^2/(2s^2)]`$. For a fixed representation,
alternating exact conditional draws preserves the joint posterior.
This argument does not establish invariance when the artificial
counts or number of parts change with the chain.

## Derivation

**Step 1.** Logit with `trials` $`n`$ uses the identity in [`bt::polya::draw()`](bt__polya__draw.md).
Thus $`w\mid x\sim\mathrm{PG}(n,x)`$ and $`k=y-n/2`$.

**Step 2.** In probit regression each trial observes the sign of a
$`N(x,1)`$ response (Albert and Chib, 1993). Expanding the sum of
squared errors gives $`w=n`$ and the sum of responses

```math
k=nx+T(y,-x)-T(n-y,x),
```

where $`T`$ is [`bt::reduced::truncated_sum()`](bt__reduced__truncated_sum.md). Reflect failures
before truncation. Large sums use moment matching.

**Step 3.** For negative binomial counts use log odds $`x-\log a`$ with
$`b=y+a`$. Expanding the shifted square gives

```math
w\mid x\sim\mathrm{PG}(b,x-\log a),\qquad k=(y-a)/2+w\log a.
```

`by_rate` instead uses a Poisson mixture when $`a>4\max(y,1)`$.
With gamma parameters shape and rate, take
$`U\sim\Gamma(a,a)`$, $`Y\mid U\sim\mathrm{Pois}(Ue^x)`$.
The joint kernel in $`U`$ is
$`U^{a+y-1}\exp[-(a+e^x)U]`$, giving the same negative binomial
on integration. Draw $`U\mid y,x\sim\Gamma(a+y,a+e^x)`$.

**Step 4.** Call [`bt::reduced::RowLaw::arrivals()`](bt__reduced__RowLaw__arrivals.md) with `rate` $`=\log U`$
for that mixture or zero for Poisson rows. The conditional times
and gaps are exact. A fitted normal mixture supplies the labels
and Gaussian coefficients. Some Polya-Gamma draws are approximate.

**Step 5.** For Student errors let $`w\sim\Gamma(a/2,a/2)`$ and
$`Y\mid w\sim N(x,s^2/w)`$. Multiplication adds a factor
$`\sqrt w\exp[-wz^2/2]`$ with $`z=(y-x)/s`$. Hence

```math
w\mid y,x\sim\Gamma((a+1)/2,(a+z^2)/2),\qquad k=wy.
```

`gamma` has rate one, so divide its draw by the conditional rate.

## What must not change

Refresh after a shape change. Student weights here are relative
precisions. [`bt::reduced::weigh()`](bt__reduced__weigh.md) keeps the scale separate.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `tests/testthat/test-latent-sampler.R`
* `maths/checks/row-identities.wl`

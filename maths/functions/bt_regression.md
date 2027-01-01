<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Regression likelihood and prior coordinates

Bind the training design to the observation model and its replay.

| | |
| --- | --- |
| Function | `bt_regression()` in [R/regression.R](../../R/regression.R) |
| Refers to | [`.auxiliary_statements()`](dot-auxiliary_statements.md), [`.compile_model()`](dot-compile_model.md), [`.rows_code()`](dot-rows_code.md), [`bt_component_scales()`](bt_component_scales.md), [`bt_contributions()`](bt_contributions.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`.bridge_binding()`](dot-bridge_binding.md), [`.check_term_priors()`](dot-check_term_priors.md), [`.rows_code()`](dot-rows_code.md), [`BetaLogit::randomSample()`](BetaLogit__randomSample.md), [`bt_component_scales()`](bt_component_scales.md), [`bt_gate_prior()`](bt_gate_prior.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_rows()`](bt_rows.md), [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | `src/gaussian-nodes.cpp` |

## Model and estimand of the regression posterior

Given design $`X`$ and data $`y`$, let $`u`$ include coefficients,
gates, scales and explicit auxiliaries. The default formula contribution
is $`\eta=Xc`$, with $`c_j=m_j b_j`$ for raw coefficient $`b_j`$
and multiplier $`m_j`$. Gaussian, latent and row likelihoods can
replace $`c`$ with `gaussian$coefficients`. For a common SD with
log-scale slopes $`\gamma`$ and slope design rows $`S_i`$,

```math
\sigma_i=\tau\exp(S_i\gamma),\qquad p(u\mid y)\propto L(y\mid\eta,\sigma,u)\,F(y,u)\,\pi(u).
```

The caller defines the joint likelihood. Separate component SDs can
replace the common scale. The factor $`F`$ is one unless an improper
prior has a replacement. A Gaussian reduction targets the marginal
posterior after integrating the group innovations.

## Derivation

**Step 1.** Expand term priors to `design$ids`. Bind each alias to its owner.
The rank screen takes the original design columns selected by
`.law_improper()`. A null direction leaves $`Xb`$ unchanged.
The screen can reject a proper posterior because it ignores multipliers,
observations using aliases and replacement factors. Full rank alone
does not establish propriety.

**Step 2.** `contribution` uses the same multipliers as [`bt_contributions()`](bt_contributions.md).
Sum its products with `X` to form `eta`. For `scale`, exponentiate
the sum over `XS` and multiply by the natural SD `tau` to get
`spread`. The compiler allows negative `spread` because it checks
neither the prior nor the null of the common `tau` for nonnegative
support. If `improper` replaces the prior of `tau`, `relative`
exposes $`\exp(S_i\gamma)`$ to the factor without depending on
$`\tau`$. The prior stays on $`\tau`$, so this calculation
requires no density transformation. See [`bt_component_scales()`](bt_component_scales.md)
for the alternative predictors.

**Step 3.** For [`bt_gaussian()`](bt_gaussian.md), `.gaussian_code()` binds `btBeta` (possibly
replaced by `gaussian$coefficients`), `btScale` $`s`$ and
relative `btLoading` $`A`$. With offset $`o`$, group design
$`Z`$, relative precision $`W`$ and independent standard normal
vectors $`z,e`$, the model is

```math
y=o+X\beta+sZA z+sW^{-1/2}e.
```

Put $`r=W^{1/2}(y-o-X\beta)/s`$, $`B=W^{1/2}ZA`$,
$`H=I+B^\top B`$ and $`h=B^\top r`$. Completing the square gives

```math
\|r-Bz\|^2+\|z\|^2=r^\top r-h^\top H^{-1}h+(z-H^{-1}h)^\top H(z-H^{-1}h).
```

Integrating cancels the normal prior constant and leaves the
determinant factor $`|H|^{-1/2}`$. The reduced observation node
scores the same density as [`bt_gaussian_loglik()`](bt_gaussian_loglik.md).

```math
L=(2\pi s^2)^{-n/2}|W|^{1/2}|H|^{-1/2}\exp[-(r^\top r-h^\top H^{-1}h)/2].
```

No group column is sampled in this fit. For each retained parameter
row [`bt_gaussian_effects()`](bt_gaussian_effects.md) can recover a joint draw of
$`z\mid y,\beta,s,A\sim N(H^{-1}h,H^{-1})`$. Physical effects
are $`sAz`$.

**Step 4.** With [`bt_latent_gaussian()`](bt_latent_gaussian.md) the Gaussian update instead conditions
on augmented row statistics. Keep conditional innovations as
`auxiliary` and supply the original observation equations for `replay`.
With [`bt_rows()`](bt_rows.md), [`.rows_code()`](dot-rows_code.md) builds the predictors and replay
conditional on the explicit group innovations. Both routes score
the original rows given the effects.

**Step 5.** Pass the observation body, input data and sources to [`.compile_model()`](dot-compile_model.md).
Ordinary auxiliary laws use [`.auxiliary_statements()`](dot-auxiliary_statements.md). Replay of
a bound effect uses the saved innovation in the same position.

## What must not change

A reduction replaces the observation statements. Include each observation
once. Keep the residual SD outside the Gaussian factorization. The reduced
route excludes separate scale designs and `improper` replacements.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-regression.R`, `tests/testthat/test-gaussian-reduced.R`,
`tests/testthat/test-latent-sampler.R` and `tests/testthat/test-rows.R`

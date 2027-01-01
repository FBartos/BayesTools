<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior ordinate of the likelihood shape

Averages conditional densities for negative binomial and Student models
from [`bt_latent_gaussian()`](bt_latent_gaussian.md).

| | |
| --- | --- |
| Function | `bt_shape_ordinate()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_mean_mcse()`](bt_mean_mcse.md) |
| Referred to by | [`bt::reduced::ShapeProfile::operator()`](bt__reduced__ShapeProfile__operator.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/latent_rows.h` |

## Model and estimand of the shape density

Given shape $`a>0`$, full predictor $`\eta`$ and scale $`s`$,
rows are independent negative binomial with mean $`e^{\eta_i}`$ and
variance $`e^{\eta_i}+e^{2\eta_i}/a`$, or
$`y_i=\eta_i+s T_i`$ with $`T_i\sim t_a`$.
With proper independent prior density $`\pi`$ and row likelihood
product $`L_j(a)`$ at posterior draw $`j`$ of $`(\eta,s)`$,
`man/bt_shape_ordinate.Rd` targets the density per unit of shape

```math
p(a\mid y)=\pi(a)\,\mathrm{E}_{\eta,s\mid y}\left[\frac{L_j(a)}{\int_0^\infty L_j(t)\pi(t)\,dt}\right].
```

For $`0<\pi(a)<\infty`$ the expectation is the posterior to prior
density ratio. At zero or infinite prior density the quotient is undefined
and the estimand of `ratio` is `Not stated`. The code still averages
the normalized likelihoods.

## Derivation

**Step 1.** `bt_shape_values()` uses `ShapeProfile`. Write
$`D(a,b)=\log\Gamma(a+b)-\log\Gamma(a)`$. For a count with
$`\mu=e^\eta`$, the log likelihood is

```math
D(a,y)+y(\eta-\log a)-(a+y)\log(1+\mu/a)-\log(y!).
```

For a Student residual $`r=(y-\eta)/s`$ it is

```math
D(a/2,1/2)-\tfrac12\log a-\tfrac{a+1}{2}\log(1+r^2/a)-\log(s\sqrt{\pi}).
```

The profile drops the last term of each display, constant in shape.

**Step 2.** `use` thins the draws evenly. `breaks` uses log shape quantiles
of all draws and prior quantiles, with widening outer panels.
On a panel $`[l,l+d]`$ set $`x=l+d u`$, $`t=e^x`$.
The prior mass at a unit-interval Legendre node $`u_h`$ with
weight $`w_h`$ is approximated by

```math
\exp(\mathrm{mass}_h)=\pi(e^{x_h})e^{x_h}d w_h.
```

Beyond the outer `ends`, use the likelihood at each end times the
corresponding prior tail probability. A divergent prior density at a
finite endpoint can cause the rule to miss mass and inflate the ordinate.

**Step 3.** Within a draw subtract `top`, the maximum log weighted likelihood,
before summing exponentials for the denominator. `height` divides
the likelihood at `at` by this sum with its scale restored.
`ratio` averages the heights and `values` multiplies by the prior density.

**Step 4.** [`bt_mean_mcse()`](bt_mean_mcse.md) uses heights divided by their mean with `chain`
labels. The largest share is the maximum height divided by their
sum. The refinement diagnostic is $`|\bar h_6/\bar h_{12}-1|`$
for six and twelve nodes per panel when the mean is positive.
At zero mean height `relative_mcse` and `max_weight_share` are missing
and `quadrature_relative_change` is zero.

## What must not change

* Normalize within draws and retain shape-dependent gamma terms.
* Include offsets and realized group effects in `linear`. The log-scale
  Jacobian enters the integral only. The tail approximation and rule
  comparison give no error bound.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Jeffreys priors

Declares kernels evaluated by [`bt_log_density()`](bt_log_density.md) and the JAGS module.

| | |
| --- | --- |
| Function | `prior_jeffreys()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`bt_log_density()`](bt_log_density.md) |
| Referred to by | [`.compile_model()`](dot-compile_model.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`bt_law_jags()`](bt_law_jags.md), [`prior()`](prior.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/normal_sweep.h` |

## Model and estimand of one parameter with the others held fixed

For likelihood $`p(y\mid t)`$ use

```math
\pi(t)\propto\sqrt{I(t)},\qquad I(t)=-E_t[\partial_t^2\log p(Y\mid t)].
```

The three choices in the scalar law help are a location, a positive scale
and a Gamma shape at a fixed mean.

## Derivation

**Step 1.** In a regular location family translating the observation removes the
parameter from the expected curvature. For a scale family
$`p(y\mid t)=h(y/t)/t`$, each derivative brings a factor $`1/t`$
after standardization. The kernels are 1 and $`1/t`$.

**Step 2.** For Gamma shape $`a`$ and known mean $`m`$, rate is $`a/m`$.

```math
\ell=a\log(a/m)-\log\Gamma(a)+(a-1)\log y-ay/m,\qquad -\ell''=\psi_1(a)-1/a.
```

`.log_gamma_shape_information()` returns the log difference at `x`
equal to $`a`$. The log kernel is half of this.

**Step 3.** At small shape the trigamma recurrence gives leading term $`a^{-2}`$.
Below $`10^{-8}`$ use this term. Above 50 subtract the leading
$`1/a`$ analytically in the trigamma expansion, leaving

```math
I(a)\simeq[1+1/(3a)-1/(15a^3)+1/(21a^5)]/(2a^2).
```

## What must not change

The mean stays fixed when differentiating. These are improper kernels
with no CDF, quantiles, simulation or normalized moments. The arbitrary
factor must cancel for evidence comparisons. At zero R returns the
divergent right limit for scale and Gamma shape, while the JAGS
module excludes zero from both supports.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`, `maths/checks/scalar-laws.wl`

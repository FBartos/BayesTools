<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mixing precision of a Student or Laplace coefficient

Augments one slab for [`Sweep::run()`](bt__normal__Sweep__run.md).

| | |
| --- | --- |
| Function | `bt::normal::Scale::log_density()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`prior()`](prior.md) |
| Referred to by | [`bt::normal::Rescaled::operator()`](bt__normal__Rescaled__operator.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`bt::normal::Sweep::scale()`](bt__normal__Sweep__scale.md), [`bt_normal_chain()`](bt_normal_chain.md) |
| Name also occurs in | `.odds_law()`, `.ordinate_integrate()`, `.pair_factor()`, `.variance_law()`, `bt_ordinate()`, `src/deleted_rows.h`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/latent_rows.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h` |

## Model and estimand of a latent scale

After removing the location and all other scales, `z` has the Student
law of [`prior()`](prior.md) with `df` $`\nu`$ or the unit variance Laplace law.
Write $`z\mid v\sim N(0,v)`$, $`v=e^{2t}`$ with `at` $`t`$.
Preserve the joint law of the slab and its precision $`\lambda=1/v`$.

## Derivation

**Step 1.** Student mixing gives $`\lambda\sim\mathrm{Gamma}(a,a)`$ in shape
and rate with $`a=\nu/2`$. Multiplying by the normal density gives
$`\lambda\mid z\sim\mathrm{Gamma}(a+1/2,a+z^2/2)`$.
With $`|d\lambda/dt|=2\lambda`$ the prior density of `at` is

```math
p(t)=2a^a\exp(-\nu t-a e^{-2t})/\Gamma(a).
```

**Step 2.** For Laplace, $`v\sim\mathrm{Exp}(1)`$ gives
$`p(t)=2\exp(2t-e^{2t})`$. Integrating the normal gives
$`p(z)=\exp(-\sqrt{2}|z|)/\sqrt{2}`$. Thus

```math
p(v\mid z)=\frac{\exp(-v-z^2/(2v)+\sqrt{2}|z|)}{\sqrt{\pi v}}.
```

**Step 3.** Multiply by $`|dv/d\lambda|=\lambda^{-2}`$ for the inverse
Gaussian with mean $`1/u`$, shape 2, for $`u=|z|/\sqrt{2}>0`$.
In `draw` the two roots for $`v`$ solve
$`(v-u)^2=2yv`$, $`4y\sim\chi^2_1`$. The larger `root` $`r`$
has probability $`r/(r+u)`$, otherwise take $`u^2/r`$
(Michael, Schucany and Haas, 1976). At $`z=0`$ take $`2y`$.

## What must not change

`log_density` drops only constants in the log SD. The draw with `z`
conditions on the current slab, even for an inactive auxiliary value.

## Decisions

None recorded

## Checks

* `tests/testthat/test-normal-sweep.R`
* `tests/testthat/test-maths-normal-scales.R`

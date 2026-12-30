<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior density after Gaussian noise

Integrates a prior against the normal window of a Gaussian ordinate.

| | |
| --- | --- |
| Function | `.log_smoothed_density()` in [R/smoothed-density.R](../../R/smoothed-density.R) |
| Uses | `.has_atom()`, `.law_logadd()`, `.ordinate_error()`, [`bt_gl_rule()`](bt_gl_rule.md), [`bt_law_probability()`](bt_law_probability.md), [`bt_log_density()`](bt_log_density.md), [`bt_quantile()`](bt_quantile.md) |
| Used by | [`.configuration_laws()`](dot-configuration_laws.md) |

## Model and estimand of the normal convolution

Let $`X`$ have continuous prior density $`f`$ and independently
$`Z\sim N(0,s^2)`$. The target at `at` is

```math
\log f_{X+Z}(t)=\log\int f(x)\frac{\exp[-(x-t)^2/(2s^2)]}{s\sqrt{2\pi}}\,dx.
```

## Derivation

**Step 1.** Mix component integrals with their prior weights. For an unrestricted
normal add variances. For a beta pole at one, split at `cut`, weight by
branch masses and reflect the upper part by $`x\mapsto 1-x`$,
swapping shapes and reflecting `at` with unit absolute Jacobian.

**Step 2.** Factor the normal density at `center` $`c`$, the nearest supported
point to $`t`$. The remaining exponential in `height` is

```math
\exp[-(x-c)(x+c-2t)/(2s^2)].
```

Use prior quantiles, bounds, the Laplace cusp and steps around
$`c`$ of scale $`s^2/(s+|t-c|)`$ to place finite panels.

**Step 3.** Write distance from `end` as $`d(u)`$ for a unit Legendre node.
For panel length $`D`$ and nearest distance $`a`$, the maps and
absolute derivatives (`slope`) are

```math
(Du^4,4Du^3),\quad(a+Du,D),\quad(a e^{ku},ka e^{ku}),\qquad k=\log(1+D/a).
```

Use the first at a bound or cusp and the last on wide panels with
positive `near`. Sum weighted heights and restore the factored log density.

## What must not change

Keep the normalizing constant and the panel derivative. This integral belongs to Gaussian ordinates. Point tests use the unsmoothed prior.

## Decisions

None recorded

## Checks

* `tests/testthat/test-smoothed-density.R`

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior height from continuous draws

Estimates the log ordinate used by [`bt_test()`](bt_test.md) and [`bt_density_ratio()`](bt_density_ratio.md).

| | |
| --- | --- |
| Function | `bt_draws_log_density()` in [R/density-ratio.R](../../R/density-ratio.R) |
| Refers to | [`bt_density_ratio()`](bt_density_ratio.md), [`bt_test()`](bt_test.md) |
| Referred to by | [`bt_reflect_kde()`](bt_reflect_kde.md), [`bt_test()`](bt_test.md) |
| Name also occurs in | `bt_density_ratio()`, `bt_test()` |

## Model and estimand of the posterior ordinate

For draws $`x_i`$ from a continuous posterior on $`[L,U]`$,
estimate $`\log f(t\mid y)`$ at `at` using a Gaussian kernel or a
normal approximation.

## Derivation

**Step 1.** For the normal approximation insert the sample mean and sample SD
into the normal log density. For KDE take $`h`$ from `bw.nrd0()`.

**Step 2.** Reflect once in each finite end. `images` contains each original and
each reflection, counting coincidences. A reflected kernel has the
same height as the original at the mirror point.

```math
\widehat f(t)=\frac{1}{nh\sqrt{2\pi}}\sum_{z\in\mathrm{images}}\exp\left[-\frac{(t-z)^2}{2h^2}\right].
```

**Step 3.** `.kernel_log_density()` subtracts the largest exponent `top` before
summing and adds it back after taking logs.

## What must not change

Divide by the original draw count. With two finite ends the first reflections alone can leave mass outside the interval.

## Decisions

None recorded

## Checks

* `tests/testthat/test-density-ratio.R`
* `tests/testthat/test-maths-hypotheses.R`

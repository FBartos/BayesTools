<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reflected Gaussian kernel on a grid

Evaluates the kernel of [`bt_draws_log_density()`](bt_draws_log_density.md) in `reflect_kde()`.

| | |
| --- | --- |
| Function | `bt_reflect_kde()` in [R/native-kernels.R](../../R/native-kernels.R) |
| Refers to | [`bt_draws_log_density()`](bt_draws_log_density.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of bounded kernel heights

Estimate a continuous density on $`[L,U]`$ from $`n`$ draws
with bandwidth $`h`$ (`bw`, default `bw.nrd0()`).

## Derivation

**Step 1.** Let $`\varphi`$ be the standard normal density and $`B`$ the
finite ends. Reflecting across $`b`$ sends $`x_i`$ to $`2b-x_i`$
with unit absolute derivative. Thus for each `eval_x` in support use

```math
\widehat f(t)=\frac{1}{nh}\sum_i\left[\varphi((t-x_i)/h)+\sum_{b\in B}\varphi((t-2b+x_i)/h)\right].
```

**Step 2.** Set the result to zero off support. One reflection recovers all
mass on a half-line. With two finite ends the integral can fall short of one.

## What must not change

Retain the original sample size and only the first image at each end.

## Decisions

None recorded

## Checks

* `tests/testthat/test-density-ratio.R`
* `tests/testthat/test-maths-hypotheses.R`

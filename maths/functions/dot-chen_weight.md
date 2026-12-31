<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional working density for IWMDE

Fits the proposal that [`bt_ordinate()`](bt_ordinate.md) evaluates at the sampled coordinate.

| | |
| --- | --- |
| Function | `.chen_weight()` in [R/ordinate-control.R](../../R/ordinate-control.R) |
| Refers to | [`bt_ordinate()`](bt_ordinate.md) |
| Referred to by | [`.log_normal_interval()`](dot-log_normal_interval.md), [`.tail_chart()`](dot-tail_chart.md), [`bt_ordinate()`](bt_ordinate.md) |
| Name also occurs in | `bt_ordinate()` |

## Model and estimand of the IWMDE proposal

For draws $`X_i\mid U_i=u_i`$ from a continuous posterior on
$`(l_i,h_i)`$, construct a working density $`w_i`$ given the
nuisance state. Return $`\log w_i(X_i)`$. The identity requires
$`\int_{\{x:p_i(x)>0\}}w_i(x)\,dx=1`$ for conditional density
$`p_i`$. The fit does not detect gaps inside the bounds.

## Derivation

**Step 1.** Within each `stratum`, pool rows by which endpoints are finite.
Use each row's own limits. With neither finite use $`z=x`$.
With one use $`z=x-l_i`$ or $`z=h_i-x`$. Each has unit
absolute derivative. With both use

```math
z=\log\frac{x-l_i}{h_i-x},\qquad \left|\frac{dz}{dx}\right|=\frac{h_i-l_i}{(x-l_i)(h_i-x)}.
```

With several strata, return a missing weight for a pool with fewer than
`least` distinct values, whose fitted proposal would not be reliable.

**Step 2.** For $`n`$ rows project `z` onto an intercept and `nuisance`
by least squares. Use the mean alone without predictors or when
rank is at least $`n-1`$ or residual sum of squares is zero.
With fitted `mu` and $`s^2=\sum_i(z_i-\mu_i)^2/(n-1)`$ use

```math
\phi_i(z)=\frac{1}{s\sqrt{2\pi}}\exp[-(z-\mu_i)^2/(2s^2)].
```

**Step 3.** For one bound let $`S_i`$ be the Normal survival function.
Solve $`S_i(a)=0.975 S_i(0)`$ and $`S_i(b)=0.025 S_i(0)`$.
The retained interval has mass $`0.95 S_i(0)`$. Hence

```math
w_i(x)=\frac{\phi_i(z)\,\mathbf 1[a\le z\le b]}{S_i(a)-S_i(b)}.
```

Otherwise use $`\phi_i(z)|dz/dx|`$, adding `jac` on the log scale.

## What must not change

Keep predictors fixed under focal replacement. A compact proposal can
give a row zero weight. That row still counts in the posterior mean.

## Decisions

None recorded

## Checks

`maths/checks/conditional-ordinates.wl` and `tests/testthat/test-maths-draws.R`

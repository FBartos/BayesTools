<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Polya-Gamma weights for log odds

[`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) uses these weights in binomial and
negative binomial rows (Polson, Scott and Windle, 2013).

| | |
| --- | --- |
| Function | `bt::polya::draw()` in [src/polya_gamma.h](../../src/polya_gamma.h) |
| Refers to | [`bt::polya::unit()`](bt__polya__unit.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Referred to by | [`bt::polya::unit()`](bt__polya__unit.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Name also occurs in | `.further_peaks()`, `.lattice_average()`, `.lattice_shift()`, `.line_average()`, `.line_peaks()`, `.line_sums()`, `bt_averaged_loglik()`, `bt_effect_loglik()`, `bt_normal_effects()`, `src/bt_covariance_factors.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the conditional Polya-Gamma weight

For positive shape $`b`$ and tilt $`c`$, the target law is

```math
W=\sum_{k\ge1}G_k/r_k(c),\quad G_k\sim\Gamma(b,1)\ \mathrm{independently},\quad r_k(c)=2\pi^2(k-1/2)^2+c^2/2.
```

Its Laplace transform is
$`[\cosh(c/2)/\cosh(\sqrt{c^2+2t}/2)]^b`$ by the product for
cosh. This is the tilt by $`\exp(-c^2W/2)`$ of the zero-tilt law.

## Derivation

**Step 1.** Set $`t=x^2/2`$ at zero tilt. Factoring the logistic denominator
as $`2e^{x/2}\cosh(x/2)`$ gives

```math
\frac{e^{yx}}{(1+e^x)^b}=2^{-b}e^{(y-b/2)x}E_0[e^{-Wx^2/2}].
```

Thus the conditional weight at predictor $`x`$ has tilt $`x`$.
Shapes add by multiplication of transforms. For $`b\le4`$
draw each whole unit by [`bt::polya::unit()`](bt__polya__unit.md) and retain the fraction.

**Step 2.** In the series branch, `terms()` uses seven terms for original
shape $`b_0<4`$ and $`\lceil(2240 b_0)^{1/5}\rceil`$ otherwise.
For remaining shape $`b`$, `tail()` matches the tail moments
at $`u=|c|`$ if $`|c|\ge1`$, else zero. Differentiating
the log transform twice gives the unit mean and variance

```math
M=\tanh(u/2)/(2u),\qquad V=(\sinh u-u)/(4u^3\cosh^2(u/2)),
```

with limits $`1/4,1/24`$. Subtract prefix sums of
$`1/r_k(u)`$ and $`1/r_k(u)^2`$ to obtain `first` $`m`$
and `second` $`v`$. Match a gamma to mean $`bm`$ and variance
$`bv`$, then tilt this approximation to the requested argument:

```math
\mathrm{shape}=bm^2/v,\qquad \mathrm{rate}=m/v+(c^2-u^2)/2.
```

**Step 3.** When $`\max(b,1)e^{-|c|}<10^{-5}`$, retaining only the leading
exponentials in the transform gives
$`\exp[b(|c|-\sqrt{c^2+2t})/2]`$. This is inverse Gaussian with
mean $`\mu=b/(2|c|)`$ and shape $`\lambda=b^2/4`$.
For this and the unit sampler, solve
$`\lambda(X-\mu)^2/(\mu^2 X)=Z^2`$ for standard normal $`Z`$.
With $`y=\mu Z^2/\lambda`$, the small root is
$`x=2\mu/(2+y+\sqrt{y(4+y)})`$. The inverse Gaussian density
times the inverse derivative at each root gives relative weights
$`\mu:x`$ for $`x,\mu^2/x`$.

## What must not change

Retain fractional shape. Moment matching and the inverse Gaussian
limit approximate the infinite series. The skewness error depends
on shape and tilt and can exceed $`3\times10^{-4}`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `tests/testthat/test-latent-sampler.R`
* `maths/checks/row-identities.wl`

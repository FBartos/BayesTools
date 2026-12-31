<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Product of a total and a shifted Beta share

[`.ordered_eval_component()`](dot-ordered_eval_component.md) uses this law for two nonzero weight values.

| | |
| --- | --- |
| Function | `.ordered_affine_beta_prob()` in [R/ordered-beta.R](../../R/ordered-beta.R) |
| Refers to | [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`.ordered_product_s_density()`](dot-ordered_product_s_density.md), [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md) |
| Referred to by | [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md) |
| Name also occurs in | `.ordered_eval_component()` |

## Model and estimand of an affine Beta product

Let $`L=b+ST`$ with a fixed offset, a continuous total independent of
$`S=d_0+aU`$, $`U\sim\mathrm{Beta}(A,B)`$, and distinct nonzero
ends $`d_0,d_1=d_0+a`$. Find the density and strict tails at $`x`$.

## Derivation

**Step 1.** Set $`y=x-b`$. The density `f_s_beta` is
$`f_U((s-d_0)/a)/|a|`$. For $`y\ne0`$ use
[`.ordered_product_s_density()`](dot-ordered_product_s_density.md). `mid_fn` integrates in $`u`$
or directly in $`s`$ on narrow interior panels. Split at zero,
total bounds, quantiles and the Laplace kink mapped by $`s=y/t`$.

**Step 2.** Integrate both tails over the full Beta rule. For instance

```math
P(L<x)=E[1_{S>0}F_T(y/S)+1_{S<0}(1-F_T(y/S))].
```

**Step 3.** At a nonzero outer corner $`s_e t_e`$, the inward distance
$`D=|y-s_e t_e|`$ is to first order
$`|t_e|\,|s-s_e|+|s_e|\,|t-t_e|`$. The projection order $`p`$
is $`A`$ at $`d_0`$ or $`B`$ at $`d_1`$, with coefficient
$`1/[|a|^p B(A,B)]`$. For total coefficient $`C_t`$ and order
$`q`$, convolving the two scaled powers gives

```math
\frac{C_t\int_0^D z^{p-1}(D-z)^{q-1}\,dz}{B(A,B)|a t_e|^p |s_e|^q}=\frac{C_t B(p,q)D^{p+q-1}}{B(A,B)|a t_e|^p |s_e|^q}.
```

Sum the inward limits from all attaining `corner_specs`.

**Step 4.** For $`y=0`$ and a crossing, `u_zero` is $`-d_0/a`$. Opposite
signs give the lower tail. Conditioning on the total gives
$`f_S(0)E[1/|T|]`$, infinite for active total order at most one.
Otherwise the projection stays away from zero. Integrate
$`1/|S|`$ and use [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md).

## What must not change

Reverse tails for a negative projection. Outer corner limits use
the sum of orders, while an interior collision can diverge at equality.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` checks two nonzero endpoints,
including a projection that crosses zero.

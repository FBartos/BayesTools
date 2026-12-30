<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior law within one ordered gate and mixture case

[`.ordered_linear_probability()`](dot-ordered_linear_probability.md) and [`.ordered_linear_partition()`](dot-ordered_linear_partition.md) call
this before averaging over the discrete states.

| | |
| --- | --- |
| Function | `.ordered_eval_component()` in [R/ordered-eval.R](../../R/ordered-eval.R) |
| Refers to | [`.convolve_pair()`](dot-convolve_pair.md), [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_linear_partition()`](dot-ordered_linear_partition.md), [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`.ordered_normal_mixture_prob()`](dot-ordered_normal_mixture_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md), [`.ordered_smooth_t_prob()`](dot-ordered_smooth_t_prob.md) |
| Referred to by | [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`.ordered_normal_mixture_prob()`](dot-ordered_normal_mixture_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md), [`.ordered_smooth_t_prob()`](dot-ordered_smooth_t_prob.md) |
| Name also occurs in | `.ordered_linear_partition()`, `.ordered_linear_probability()` |

## Model and estimand of an ordered component

Fix the gate configuration and mixture choices. Let $`b`$ contain
the constants, $`M`$ the remaining scalar sum, and $`T_j`$ the
independent continuous ordered totals. For one remaining Dirichlet
allocation $`W\sim\mathrm{Dirichlet}(\alpha)`$ independent of those
variables the contrast is

```math
L=b+M+c_f^\top W+\sum_j T_j c_j^\top W.
```

Here $`c_f`$ combines point totals. Find the continuous density of
$`L`$ at $`x`$, its probabilities strictly below and above $`x`$
and its mass there. A deterministic case also supplies the atom location.

## Derivation

**Step 1.** `.reduce_linear_component()` supplies scalar constants and active
laws. For each allocation sum point totals times their weight
vectors in `c_fixed`. Equal entries give a constant because
$`\sum W_i=1`$. Combine it with `fixed_w` and `fixed_x` in
`offset`. Without a random contribution return the point at
$`b`$. With only scalar laws use an affine law or a convolution.
More than one active independent allocation is unsupported.

**Step 2.** For independent normal totals with proportional vectors
$`c_2=r c_1`$, replace the pair by $`T_1+rT_2`$. Its mean is
$`\mu_1+r\mu_2`$ and variance $`\sigma_1^2+r^2\sigma_2^2`$.
This uses the same allocation in both terms.

**Step 3.** With only point totals, two distinct weights give an affine Beta
law and equally spaced distinct weights on a flat simplex give a
shifted and scaled Irwin-Hall law by [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md).
For spacing `h` divide the density by $`h`$ and evaluate the
tails at `x_s` $`=(x-b-v_1)/h`$. Other pure point-total
projections still requiring integration are refused.

**Step 4.** For one continuous total alone, condition on $`S=c^\top W`$.
With $`y=x-b`$ the density integral is $`E[f_T(y/S)/|S|]`$
away from zero. Use [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md) if one of two
weights is zero, [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md) for two nonzero
weights, [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md) for flat equal spacing
or [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md) for three weights.
[`.ordered_smooth_t_prob()`](dot-ordered_smooth_t_prob.md) conditions on the total near an interior
zero for totals separated from zero. Exact knots use limits.
Unresolved proximity to a knot can cause a density refusal.

**Step 5.** For a scalar $`M=wX`$ and a fixed-total projection $`S=c_f^\top W`$
the convolution is

```math
f_L(x)=\int f_S(s) f_X((y-s)/w)\,\frac{ds}{|w|},\qquad P(L<x)=E[F_M(y-S)].
```

[`.convolve_pair()`](dot-convolve_pair.md) handles an affine Beta projection. For a uniform
sum split at its knots and the reflected bounds `s_b` of the scalar.
If $`f_X`$ behaves as $`C d^{q-1}`$ in distance to a bound,
scaling gives coefficient $`C/|w|^q`$. In `eval_sc_panel` set
the distance in projection units to $`\Delta z^{1/q}`$.
The power times the Jacobian gives $`C\Delta^q/(q|w|^q)`$.
Tails retain the Jacobian $`\Delta z^{1/q-1}/q`$.

**Step 6.** For three general weights, use the two sticks $`u,z`$ of
[`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md). When all projection values
are inside the scalar range use `sn_full`. Otherwise `eval_3s_one`
intersects $`s=h(u)-D(u)z`$ with
$`[y-\max M,y-\min M]`$, where

```math
h(u)=v_3-(v_3-v_1)u,\qquad D(u)=(v_3-v_2)(1-u).
```

The endpoints in $`z`$ give `z_in_lo` and `z_in_hi`. For tails
add the excluded Beta masses to the respective sides. For density
set $`z=z_{\rm lo}+\Delta z\,t`$ with width `dz`. A Beta endpoint
order $`a`$ and a scalar endpoint order $`q`$ give the combined
order $`a+q-1`$, counting each absent power as order one. With
these two orders `p0` and `p1` integrate against a Beta rule in
$`t`$, multiplying by

```math
\frac{\Delta z\,B(p_0,p_1)}{B(A_2,A_3)}\frac{z^{A_2-1}(1-z)^{A_3-1}f_X((y-s)/w)}{t^{p_0-1}(1-t)^{p_1-1}|w|}.
```

This is `exp(lt)` before the outer reweighting.

**Step 7.** For the outer rule split where either endpoint of the moving
interval meets a scalar bound. At such a `vc` let $`d`$ be
the gap in projection units. A shrinking overlap contributes

```math
\int_0^d r^{a-1}(d-r)^{q-1}\,dr=d^{a+q-1}B(a,q).
```

For an overlap extending away from the contact and $`a+q<1`$,
substituting $`r=d t/(1-t)`$ gives

```math
\int_0^\infty r^{a-1}(d+r)^{q-1}\,dr=d^{a+q-1}B(a,1-a-q).
```

Exchange $`a,q`$ for the other orientation. `eval_vc_small`
multiplies by the outer density, $`C/|w|^q`$ and
$`1/[D(u)^a B(A_2,A_3)]`$. The gap is `d21` or `d31` times
$`|u-v_c|`$. Use a power substitution with order `pw`
$`=a+q`$. At a stick end include its own power and reweight
changed Beta shapes by the original density divided by the rule
density. At a vertex of concentration $`A_j`$ let
$`p=\sum_{i\ne j}A_i`$. An interior collision diverges for
$`p+q\le1`$. An outer touch instead contributes the limit of

```math
\frac{C B(p,q) E[H^{-p}]}{|w|^q B(A_j,p)}d^{p+q-1},
```

with `h_z` $`=H`$ the average distance to the other vertices
using their normalized shares. Reflection at the middle knot
exchanges the tails.

**Step 8.** With one scalar and one random ordered total and no variable
fixed-total part, the nonnormal route averages the convolution
of $`wX+sT`$ over Beta or uniform-sum nodes `sn`. At $`s=0`$
only the scalar remains.

**Step 9.** For independent untruncated normals put $`s_j=c_j^\top W`$.
Conditional on the common allocation the contrast is normal with

```math
m(W)=m_0+c_f^\top W+\sum_j s_j\mu_j,\qquad v(W)=v_0+\sum_j s_j^2\sigma_j^2.
```

Here `m0` and `v0` are the moments of $`b+M`$. Sum concentrations
only for identical rows of `C_mat`. `S_mat` projects all columns
together with two or three distinct rows. Pass `mu_k` and the square
root of `var_k` to [`.ordered_normal_mixture_prob()`](dot-ordered_normal_mixture_prob.md) using the
conditional normal density and tails at each node.

**Step 10.** For one column split near the mean crossing and variance minimum
with `gauss_s_knots`. For fixed totals the numerical window extends
ten scalar SDs either side of the crossing, assigning the outside
masses to the corresponding tails. A uniform shift on
$`[c_0,c_1]`$ instead integrates analytically. With
$`z_j=(x-m_0-c_j)/\sqrt{v_0}`$ and $`G(z)=z\Phi(z)+\phi(z)`$,
differentiation gives $`G'=\Phi`$, hence

```math
f_L(x)=\frac{\Phi(z_0)-\Phi(z_1)}{c_1-c_0},\qquad F_L(x)=\sqrt{v_0}\frac{G(z_0)-G(z_1)}{c_1-c_0}.
```

Use $`G(-z)`$ for the reflected tail.

**Step 11.** Without scalar variance or variable fixed part, common zero rows
give $`L-b=U\tilde Y`$ where $`U\sim\mathrm{Beta}(A_P,B_Z)`$
is the independent mass on nonzero rows. With one such row use
a scaled Beta product. With two, integrate the normal mixture
over their relative share, scaling mean and SD by $`U`$.
At zero use $`f_{\tilde Y}(0)(A_P+B_Z-1)/(A_P-1)`$ if
$`A_P>1`$ and infinity otherwise. For the general joint rule
with `v0` zero, variance is $`\|W^\top M_c\|^2`$ where `M`
contains rows of continuous weights scaled by total SDs. Check
vertices, minimize on edges by projection and solve the triangle
normal equations `A_tri` times `w12` equal to `rhs`. Refuse a
detected zero variance outside the special reductions.

## What must not change

Treat a fixed total with varying shares as random. Preserve cancellation
within each owner, strict tails and support limits. A finite quadrature
sum alone cannot establish that the defining density is finite.

## Decisions

None recorded

## Checks

`maths/checks/ordered-contrast.wl`, `tests/testthat/test-maths-t9.R`
and `tests/testthat/test-ordinates.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A total times a Dirichlet contrast with three distinct weights

[`.ordered_eval_component()`](dot-ordered_eval_component.md) uses this integral for unequal spacings
or nonuniform allocations.

| | |
| --- | --- |
| Function | `.ordered_dirichlet3_product_prob()` in [R/ordered-dirichlet3.R](../../R/ordered-dirichlet3.R) |
| Refers to | [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`.ordered_product_s_density()`](dot-ordered_product_s_density.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md), [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md) |
| Referred to by | [`.ordered_eval_component()`](dot-ordered_eval_component.md) |
| Name also occurs in | `.ordered_eval_component()` |

## Model and estimand of a three-weight product

Let $`W\sim\mathrm{Dirichlet}(A_1,A_2,A_3)`$ after grouping equal
weights, $`v_1<v_2<v_3`$, $`S=\sum_j v_j W_j`$, and let $`T`$
be an independent continuous total. For $`L=b+TS`$ with fixed offset,
find the density and strict tails at $`x`$. In particular for
$`y=x-b\ne0`$ the density is $`E[f_T(y/S)/|S|]`$.

## Derivation

**Step 1.** Reflect the weights, offset and observation together when needed,
reversing the sorted concentrations and exchanging tails. With
$`U=W_1`$ and $`Z=W_2/(1-U)`$ the Jacobian in
[`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md) gives independent Beta laws with shapes
$`(A_1,A_2+A_3)`$ and $`(A_2,A_3)`$. Given `u1` $`=u`$,

```math
l=v_2-(v_2-v_1)u,\qquad h=v_3-(v_3-v_1)u,\qquad S=h-(h-l)Z.
```

Thus `f_s_u` is $`f_Z((h-s)/(h-l))/(h-l)`$.

**Step 2.** For each active interval $`[s_L,s_U]`$ from
`.ordered_active_s_intervals()` require $`l<s_U,h>s_L`$.
`eval_2d_density` clips the following range to the unit interval,

```math
\frac{v_2-s_U}{v_2-v_1}<u<\frac{v_3-s_L}{v_3-v_1}.
```

Split also where $`l=s_L`$ or $`h=s_U`$. Integrate over
$`[\max(l,s_L),\min(h,s_U)]`$ by [`.ordered_product_s_density()`](dot-ordered_product_s_density.md),
reversing the Beta limits. For the lower tail integrate over both
full sticks, using $`F_T(y/s)`$ for positive $`s`$ and the upper
tail of $`T`$ for negative $`s`$. Small
$`A_2+A_3`$ give much mass to $`u`$ near one. The tails use the
complement $`1-u`$, and the density uses its limit
$`f_T(y/v_1)/|v_1|`$ for $`1-u<10^{-10}`$. Close to a bound $`e`$ of
$`T`$, that limit instead averages over $`Z'=W_3/(W_2+W_3)`$ the density at

```math
T=\frac y{v_1}-\frac y{v_1^2}(1-u)\{(v_2-v_1)+(v_3-v_2)Z'\},
```

zero outside the bounds and by its power of $`|T-e|`$ inside. For a density
of order $`q`$ at the bound, the limit at $`y=v_1e`$ is infinite when
$`A_2+A_3+q\le1`$.

**Step 3.** For $`v_1<0<v_2`$, aggregate the positive shares instead. Put
$`P=W_2+W_3`$, $`V=W_3/P`$. These are independent with Beta
shapes $`(A_2+A_3,A_1)`$ and $`(A_3,A_2)`$. Then

```math
H(v)=v_2+(v_3-v_2)v,\qquad S=v_1+[H(V)-v_1]P.
```

Use `nw` for $`V`$ with knots where $`H(v)=y/t`$. At each
node `a_k` is $`H(v)-v_1`$. The inner density uses
$`f_P((s-v_1)/a_k)/a_k`$ and the sign changes at `p_zero_k`.

**Step 4.** For $`v_1=0<v_2`$ the same decomposition gives $`S=P H(V)`$.
At the far total bound $`e`$ in the direction of $`y`$,
density starts at `v_cut` $`=\max(0,(y/e-v_2)/(v_3-v_2))`$
for a finite bound. Add the excluded Beta mass to the appropriate
tail. Integrate [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md) over the rest.

**Step 5.** For total order $`q`$ at $`e`$, the conditional outer corner
in step 4 contributes a power $`A_1+q-1`$ of distance from the
cut since $`H(v)-H(v_c)=(v_3-v_2)(v-v_c)`$. At $`y=v_2e`$
the outer Beta density adds power $`A_3-1`$. Thus `p_cut` is
$`A_1+q`$ at an interior cut and `p_v` is $`A_1+A_3+q-1`$
at the middle knot. For a positive order $`p<1`$ use
$`v-v_c=\Delta z^{1/p}`$, giving the multiplier $`\Delta^p/p`$
on the leading coefficient from step 4 of [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md)
times the outer Beta coefficient.

**Step 6.** More generally near vertex two write $`W_1=r z,W_3=r(1-z)`$.
The Jacobian $`r`$ gives radial power $`A_1+A_3-1`$.
At $`y=v_2 e\ne0`$, $`|y/S-e|=|e|\,|v_2-S|/|S|`$
adds power $`q-1`$ on the active side. The integral diverges
when $`A_1+A_3+q\le1`$, including logarithmic equality.
At an interior contact with vertex one the corresponding condition
is $`A_2+A_3+q\le1`$. Step 2 checks it only if a quadrature node is
close to that vertex, and step 3 bypasses the middle-knot check, so both
can give finite sums at a divergent knot.
When replacing the outer shapes $`a,b`$ by `a_use` and `b_use`
denoted $`a',b'`$, `w1_vec` restores the original law by

```math
\frac{B(a',b')}{B(a,b)}u^{a-a'}(1-u)^{b-b'}.
```

**Step 7.** At an outer vertex $`j=1,3`$, set $`p=\sum_{i\ne j}A_i`$.
The distance from $`v_j`$ is a $`\mathrm{Beta}(p,A_j)`$
mass times an independent average `h_z` of the other two distances,
weighted by their normalized shares. Hence its leading coefficient
is $`E[h_z^{-p}]/B(p,A_j)`$. As in [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md),
for inward product distance $`D`$ and total coefficient $`C_t`$
each attaining nonzero corner contributes the limit of

```math
\frac{C_t B(p,q) E[h_z^{-p}]}{B(p,A_j)|e|^p |v_j|^q}D^{p+q-1}.
```

**Step 8.** At $`y=0`$, use [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md) for one sign,
separating the nonzero mass as in step 4 if necessary. For a crossing,
opposite signs give the lower tail and the density is
$`f_S(0)E[1/|T|]`$. Step 3 gives $`f_S(0)`$ by averaging
at `p_zero_k`. If $`v_2=0`$, instead factor out
$`W_1+W_3\sim\mathrm{Beta}(A_1+A_3,A_2)`$. Multiply the
affine Beta density at zero by its mean reciprocal, infinite for
$`A_1+A_3\le1`$.

## What must not change

A knot may lie inside the support. Its divergence criterion differs
from the inward limit at an outer corner. Retain the joint simplex
law in all decompositions.

## Decisions

None recorded

## Checks

`maths/checks/ordered-contrast.wl`, `tests/testthat/test-maths-contrasts.R`
and `tests/testthat/test-ordinates.R`.

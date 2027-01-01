<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Covariance of random coefficients in observation order

Compiles the basis used by `bt_covariance_at()`, `bt_covariance_code()` and [`bt_correlation_factor()`](bt_correlation_factor.md).

| | |
| --- | --- |
| Function | `bt_covariance()` in [R/covariance.R](../../R/covariance.R) |
| Refers to | [`.correlation_law()`](dot-correlation_law.md), [`bt::evaluate_covariance_factors()`](bt__evaluate_covariance_factors.md), [`bt_correlation_factor()`](bt_correlation_factor.md), [`bt_program()`](bt_program.md) |
| Referred to by | [`.structured_factor()`](dot-structured_factor.md), [`bt::evaluate_covariance_factors()`](bt__evaluate_covariance_factors.md), [`bt_correlation_factor()`](bt_correlation_factor.md) |
| Name also occurs in | `bt_correlation_factor()`, `bt_covariance_at()`, `bt_covariance_code()`, `bt_random_law()`, `src/bt_covariance_factors.h` |

## Model and estimand of a random block

Given the scales and correlations, let $`b_i`$ be a centered vector of
$`p`$ random coefficients at observation $`i`$, with cross-covariance
$`G_{ih}DRD`$ with $`b_h`$. Here $`G`$ is `groups`, $`D=\mathrm{diag}(d)`$
contains SD multipliers and $`R`$ is a correlation matrix. In units of
the common variance the target is

```math
K_{ih}=\mathrm{Cov}(Z_i b_i,Z_h b_h)=G_{ih} Z_i D R D Z_h^\top.
```

`id` and `diag` use $`R=I`$. In `cs` and `hcs` each off-diagonal is
$`\rho`$, in `ar` and `har` it is $`\rho^{|j-k|}`$, and in `car` it is
$`\rho^{|t_j-t_k|}`$ for `index` $`t`$. In `us` the free correlations have
the LKJ density proportional to $`|R|^{\eta-1}`$ by default, with an identity
block for the columns of each unit. Two axes can instead use a scalar law.
A caller supplying separate axis SDs determines the scales directly.

## Derivation

**Step 1.** For `us`, `diag`, `hcs` and `har` with $`q>1`$ distinct SDs,
`share` ratios give Dirichlet `proportions` $`P`$ by the construction
in [`bt_program()`](bt_program.md). For `sd_index` $`a(j)`$, set
$`d_j=\sqrt{mP_{a(j)}}`$, where `variance_multiplier` $`m=q`$ for
mean variance or $`1`$ for total variance. Other blocks use $`d_j=1`$.
For a caller-supplied plan with `axis_ids`, [`evaluate_covariance_factors()`](bt__evaluate_covariance_factors.md)
divides the distinct SDs by their RMS $`\sqrt{\sum_a s_a^2/q}`$.
For zero covariance with all SDs zero, it uses denominator one
and returns zero multipliers by convention.

**Step 2.** Scalar bounds are $`(l,1)`$, with $`l=-1/(p-1)`$ for compound symmetry
from eigenvalues $`1-\rho,1+(p-1)\rho`$, $`l=0`$ for continuous time
(zero allowed), and $`l=-1`$ otherwise. The default scalar density
is $`1/(1-l)`$. For a supplied density on Fisher or logit coordinates
[`.correlation_law()`](dot-correlation_law.md) uses the inverse link and its absolute derivative

```math
z=\mathrm{atanh}(\rho),\quad z'=1/(1-\rho^2),\qquad z=\log[(\rho-l)/(1-\rho)],\quad z'=\frac{1-l}{(\rho-l)(1-\rho)}.
```

A point maps with its full mass.

**Step 3.** The vine has the columns of a unit in successive rows (`vine_order`). Row
$`i`$ has $`n_i`$ rows before its unit (`vine_first` minus one) and
$`n_i`$ free correlations. Partial correlations $`c_{ij}=2u_{ij}-1`$
give a point of the unit ball,

```math
y_{ij}=h_{ij}c_{ij},\quad h_{i,j+1}=h_{ij}\sqrt{1-c_{ij}^2}\quad(j\le n_i),\qquad L_{ii}=h_{i,n_i+1}.
```

For the first column of a unit $`L_{ij}=y_{ij}`$. Otherwise the row must be
orthogonal to the $`s`$ earlier rows of its unit. Apply for each of
them, from the last to the first, with $`a=0`$ at the start and for
$`j=1,\dots,n_i`$ the rotations

```math
(y_j,a)\leftarrow(y_j\sqrt{1-c_{tj}^2}-c_{tj}a,\;a\sqrt{1-c_{tj}^2}+c_{tj}y_j),\qquad L_{it}=-a.
```

Before the rotations of the rows that precede it, row $`t`$ is
$`(y_t,L_{tt})`$. It is orthogonal to $`(y',L_{it})`$, because the
rotations map $`(0,1)`$ to $`(-y_t,L_{tt})`$ and $`(y,0)`$ to
$`(y',-L_{it})`$. They keep the norm, so that $`R=LL^\top`$ has the unit diagonal,
the identity blocks and $`|R|=\prod_i L_{ii}^2=\prod_{i,j\le n_i}(1-c_{ij}^2)`$.

**Step 4.** Map the ball of row $`i`$ to its free correlations. The earlier rows
of its unit are orthonormal, so the volume of this linear map is
$`\prod_{m<i}L_{mm}`$, as without units. In total $`L_{ii}`$ has the
exponent $`2(\eta-1)+p-i`$, and $`y_i`$ the density proportional to
$`(1-\|y_i\|^2)^{\eta-1+(p-i)/2}`$ on the ball of dimension $`n_i`$,
independent of the other rows. Hence the partial correlations are
independent with $`a_{ij}=\eta+(p-i+n_i-j)/2`$ and

```math
f(c)=\frac{(1-c^2)^{a_{ij}-1}}{2^{2a_{ij}-1}\mathrm B(a_{ij},a_{ij})}.
```

Since $`dc/du=2`$, each `cpc` primitive is
$`\mathrm{Beta}(a_{ij},a_{ij})`$. A column without a unit has
$`n_i=i-1`$ and $`a_{ij}=\eta+(p-j-1)/2`$. For $`p=2,\eta=1`$ this
gives a uniform correlation. Undo the permutation for `corr`.

**Step 5.** For each stored pair $`j\ge k`$, `expressions` gives $`d_jd_kR_{jk}`$.
With columns $`z_j`$ of `Z`, its matrix in `kernels` is

```math
G\odot[z_j z_k^\top+\mathbf{1}_{j\ne k}z_k z_j^\top].
```

Summing these terms expands $`K`$. Native and R evaluation return the
same weights, column multipliers and pair correlations.

## What must not change

Count a shared SD once. Retain the full dimension in the vine shapes.
Symmetrize only off-diagonal kernels. Apply the common scale outside this plan.

## Decisions

`2026-10-30-centered-factors-are-exchangeable-units`.
A unit shares one SD and has zero internal correlations. The restricted
LKJ law retains correlations with other columns.

## Checks

* `tests/testthat/test-covariance.R`
* `tests/testthat/test-exchangeable.R`
* `tests/testthat/test-maths-allocation.R`
* `maths/checks/covariance-orbit.wl`

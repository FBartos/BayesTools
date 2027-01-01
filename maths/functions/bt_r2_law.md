<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior mixture over the open parts of a budget

Builds a threshold function from [`bt_r2_probability()`](bt_r2_probability.md) or [`bt_r2_average()`](bt_r2_average.md).

| | |
| --- | --- |
| Function | `bt_r2_law()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_gate_sum()`](bt_gate_sum.md), [`bt_r2_average()`](bt_r2_average.md), [`bt_r2_budget()`](bt_r2_budget.md), [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_r2_probability()`](bt_r2_probability.md) |
| Referred to by | [`bt_gate_probability()`](bt_gate_probability.md), [`bt_r2_atoms()`](bt_r2_atoms.md), [`bt_r2_average()`](bt_r2_average.md), [`bt_r2_probability()`](bt_r2_probability.md) |
| Name also occurs in | none |

## Model and estimand of a marginal budget law

Under the joint gate and allocation prior of [`bt_r2_budget()`](bt_r2_budget.md), select
the whole budget, a leaf, a term or some of its random blocks. The target $`X`$ is
its realized explained fraction, the SD of one leaf or the combined SD of the
selected blocks (the root of the sum of their variances), or a contrast of one
fixed term in residual units. Let $`A`$ mean that any selected leaf is
included. For $`P(A)>0`$ the target is the law given $`A`$ if
`conditional`, otherwise

```math
\mathcal L(X)=(1-P(A))\delta_0+P(A)\mathcal L(X\mid A).
```

If $`P(A)=0`$ only the marginal exists, a point at zero.
Extra independent shares multiply the selected variance or fraction.

## Derivation

**Step 1.** For a contrast $`w`$, `.r2_contrast()` uses spherical symmetry in
[`bt_r2_coefficients()`](bt_r2_coefficients.md). Its exact scale is
$`\|R^{-\top}w\|=\sqrt{w^\top M^{-1}w}`$ for $`M=R^\top R`$.
A smooth uses $`\|w\|/\sqrt{\mathrm{tr}(M)}`$. A single kernel
coefficient uses $`|w_j|/\sqrt{M_{jj}}`$ and its within-term cell
fraction. Multiply by the supplied `scale`.

**Step 2.** Summing Gamma shapes gives `.share_law()` for a group of shape
$`a`$ versus remaining shape $`b`$, a $`\mathrm{Beta}(a,b)`$ or one
if $`b=0`$. `.complement_law()` reflects a fixed share $`L`$ into
$`1-L`$ with unit absolute Jacobian, reversed bounds, swapped Beta
shapes or reflected normal mean. Keep the corresponding block
fraction for a single random leaf. For several random leaves of a unit
use the share of the selected blocks in its random part, one if all are selected.

**Step 3.** For whole units switching together let $`C`$ be total concentration,
$`a`$ the selected concentration and $`b`$ the other open concentration.
Conditional on the open set, independent Gamma sums give

```math
B\sim\mathrm{Beta}(a,b),\qquad S\sim\mathrm{Beta}(a+b,C-a-b),\qquad B\perp S.
```

Here $`B`$ is the selected share within open units and $`S`$ their
original fraction. For the whole budget use $`B=1`$ and the full
open shape for $`a+b`$. `.r2_open_shapes()` uses [`bt_gate_sum()`](bt_gate_sum.md)
with up to 20 interior nodes to mix over other open shapes.

**Step 4.** Under removal, realized fractions use $`B Sr/(1-r+rS)`$ times
any within-unit factors. SDs and coefficients use the full allocation
law, counting all other units in $`b`$, since closing a neighbor
leaves their scale unchanged. Under redistribution set $`S=1`$,
using open shapes. For a selection covering all potentially open
leaves without extra shares, the redistributed fraction is the total
given inclusion. Several of the random blocks of a term have the sum of
their Dirichlet weights: with weights $`w`$, their fraction is
$`\mathrm{Beta}(\sum_{A}w,\sum_{A^c}w)`$.

**Step 5.** For dependent shares, and for the fixed part of a term with some of its
random blocks, `.r2_share_draws()` samples gates and normalized
Gamma amounts, then splits halves and blocks with the declared
action. For removal keep the paired selected and retained fractions
for realized values. For redistribution divide by the retained sum.
The gates of the draws select those with an included leaf. The SD
of several leaves with gates needs these draws under removal, too, since
their sum depends on which of them are open. A multidimensional exact
contrast includes a squared direction share. Reflect its SD law
with equal signs, halving the positive tail and off-zero density.

**Step 6.** `.r2_included()` takes one minus the joint probability of all
selected gates closed, accounting for compulsory leaves and the
total. `.atom_mixture()` gives the closed point mass $`1-P(A)`$
or omits it under conditioning. Joint restrictions can make
$`A`$ impossible without preventing a conditional result or a
marginal density of $`0\cdot\infty`$ (`NaN`). `gap` flags a possible
gap for a one-dimensional exact direction with positive lower total
when no permanently competing share ensures access to zero.

## What must not change

Weight states by their joint prior. Form the realized ratio within each
state. Keep any atoms of the open law in addition to the closure mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-r2-law.R`
* `tests/testthat/test-maths-allocation.R`

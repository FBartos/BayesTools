<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a function of independent coordinates

Gives packages the priors of quantities that are neither a multiple nor a
linear combination of coordinates, for tests and prior plots.

| | |
| --- | --- |
| Function | `bt_derived_law()` in [R/derived-law.R](../../R/derived-law.R) |
| Refers to | none |
| Referred to by | [`bt_random_law()`](bt_random_law.md) |
| Name also occurs in | `.ordered_sum_law()`, `bt_node_law()` |

## Model and estimand of a derived prior

Coordinates $`X_1,\ldots,X_d`$ are independent given a state $`s`$ with
probability $`\pi_s`$, in which each has one point or continuous law. The
target is the law of $`T=g(X)`$ given that $`T`$ is defined: its density
$`f`$, its strict tails and its points.

## Derivation

**Step 1.** Write $`X_i=F_i^{-1}(U_i)`$ with $`U`$ uniform on the unit cube and
$`h(u)=g(F^{-1}(u))`$. Where $`\nabla h\ne 0`$, the coarea formula gives

```math
f(t)=\int_{\{h=t\}}\frac{dA}{\|\nabla h\|}.
```

**Step 2.** The lines parallel to axis $`i`$ cross the surface with the
area element $`dA=\|\nabla h\|/|\partial_i h|\,du_{-i}`$. With
weights $`w_i=(\partial_i h)^2/\sum_{j\in K}(\partial_j h)^2`$, which
add up to one over a set $`K`$ of axes,

```math
f(t)=\sum_{i\in K}\mathrm{E}\sum_{u_i:\,h(u)=t}\frac{|\partial_i h|}{\sum_{j\in K}(\partial_j h)^2}.
```

One axis alone has the summand $`1/|\partial_i h|`$, which has no variance
where $`h`$ turns along the line. The weights remove these points.

**Step 3.** Average over the rows of 16 Kronecker sequences with independent random shifts.
Each row has one line per axis of $`K`$, the four that move $`h`$ most. An axis
along which $`h`$ only jumps, such as the one of a random sign, is averaged and has no lines.
Evaluate $`h`$ on a grid of the logit of $`u_i`$, whose origin differs between the rows, with its slopes. A cell
with slopes of both signs at its ends has a turning point, and one has two if the cubic with the same slopes and ends
has. Add them as nodes, so that a cell holds at most one crossing. Solve it by regula falsi to
rounding and take central differences in the logits there. Turning points closer than that are missed in some rows only
and enter the error.

**Step 4.** The length of $`\{u_i: h(u)<t\}`$ on each line gives the tails.

**Step 5.** A state in which $`h`$ is constant is a point. This is decided at values all over the support of the
coordinates, since $`h`$ can hardly vary where the prior is: the correlation $`-k b/\sqrt{a^2+k^2b^2}`$ of an intercept
and a slope at a distant origin $`k`$ is close to, but not, -1. Values of $`h`$ in the rows of the prior that
differ also show that it is not constant. One in which $`h`$ only jumps, such as
$`\pm c`$, has several points, whose probabilities are the shares of the rows. States in
which $`g`$ is undefined are left out, and the others share the
probability. A state in which $`g`$ is undefined in a part of the cube only is refused,
and so is one that has a density and a point.

**Step 6.** The means of the 16 sequences are independent and unbiased. Their
standard error is the error of a state. States have independent shifts, so that
their errors add up as variances. With several free coordinates the error of a probability from
$`n`$ rows is at least $`1/(10n)`$, as rare rows can be missing from all sequences.
The probabilities of the states of up to ten gates are exact. Those of more gates are proportions of $`N`$ draws,
which add the variance of $`f_s`$ between the states divided by the number of draws in which $`g`$ is defined.

## What must not change

Neither smooth the values nor add a bandwidth. The laws are those of the
coordinates, and only the other coordinates are averaged.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-derived-law.R`

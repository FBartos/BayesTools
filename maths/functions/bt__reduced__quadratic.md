<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian information in coefficient coordinates

Supplies [`bt_gaussian_conditional()`](bt_gaussian_conditional.md) and the Gaussian sampler with
the quadratic in the original coefficients.

| | |
| --- | --- |
| Function | `bt::reduced::quadratic()` in [src/gaussian_reduced.h](../../src/gaussian_reduced.h) |
| Refers to | [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian_conditional()`](bt_gaussian_conditional.md) |
| Referred to by | [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian_conditional()`](bt_gaussian_conditional.md) |
| Name also occurs in | `bt_total_budget_line()`, `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of coefficient information

For $`y\sim N(o+X\beta,s^2V)`$ and
$`V=W^{-1}+ZA A^\top Z^\top`$ as in `man/bt_gaussian.Rd`, find the
precision numerator $`P`$, score numerator $`h`$ at zero and constant
$`C`$ such that for every $`\beta`$

```math
(y-o-X\beta)^\top V^{-1}(y-o-X\beta)=\beta^\top P\beta-2\beta^\top h+C.
```

For a latent plan these coefficients refer to its conditional kernel.

## Derivation

**Step 1.** From [`reduce()`](bt__reduced__reduce.md) unpack `Q` (the symmetric matrix $`B`$ there),
`linear` $`l`$ and constant $`C_0`$. Substitute
$`\gamma=R\beta-q`$, where $`q`$ is `qy`, into
$`\gamma^\top Q\gamma+2l^\top\gamma+C_0`$.

**Step 2.** The cross terms combine by symmetry. With local `V` equal to
$`QR`$ and `u` equal to $`Qq-l`$, collect powers of $`\beta`$:

```math
P=R^\top Q R,\qquad h=R^\top(Qq-l),\qquad C=C_0+q^\top(Qq-2l).
```

## What must not change

* `h` has the opposite sign to the linear coefficient in the quadratic.
* No inverse of the design or Jacobian is needed. This is substitution
  in a likelihood. Divide the quadratic by $`2s^2`$ in the log density.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`

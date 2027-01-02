<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint gate and innovation proposal

`gate_proposals` flips one gate and proposes the affected terms together.

| | |
| --- | --- |
| Function | `bt::rows::Effects::propose()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt::rows::Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md), [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md), [`bt::rows::Effects::approximate()`](bt__rows__Effects__approximate.md) |
| Referred to by | [`bt::rows::Effects::approximate()`](bt__rows__Effects__approximate.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of a row gate outside the exact Gaussian block

For gate state $`s`$ and innovations $`z`$ of terms whose factors
change, preserve the [`.rows_code()`](dot-rows_code.md) posterior conditional on the rest.
Let $`p_s`$ include all graph prior factors except innovations and
$`\ell_s`$ be [`Conditional::sum()`](bt__rows__Conditional__sum.md) at the resulting predictor.

```math
\pi(s,z)\propto p_s e^{\ell_s(z)}\prod_b\varphi(z_b).
```

## Derivation

**Step 1.** For each state form `base` with all changing terms removed. Use
[`Effects::approximate()`](bt__rows__Effects__approximate.md) independently for each such term against
that base, giving $`q_s(z)=\prod_b q_{sb}(z_b)`$. With no
loadings the corresponding proposal is the innovation prior.

**Step 2.** For normalized scales `maximize` first uses `base`. Alternate
five conditional mode calculations and gain updates before
constructing the proposal. Each search starts at zero so neither
direction depends on the innovations being replaced.

**Step 3.** Evaluate the old innovations under their reverse proposal and
draw new ones under the forward proposal. The flip is symmetric.
Accept a move from $`(s,z)`$ to $`(t,z')`$ with probability

```math
\min\left(1,\frac{p_t e^{\ell_t(z')}\prod_b\varphi(z'_b)\,q_s(z)}{p_s e^{\ell_s(z)}\prod_b\varphi(z_b)\,q_t(z')}\right).
```

`propose` returns each log prior minus log proposal. Their sum
plus the graph log prior and exact log likelihood gives `value`.

## What must not change

Evaluate the exact score with all changed terms restored. This is
a joint Metropolis move. Only [`Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md) permits
the integrated Gaussian gate calculation here.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
* `maths/checks/row-proposals.wl`

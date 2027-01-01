<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficients for a fixed leaf

Writes coefficient expressions and supplies the maps used by `bt_r2_sampler()`.

| | |
| --- | --- |
| Function | `bt_r2_coefficients()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`.r2_basis()`](dot-r2_basis.md) |
| Referred to by | [`.check_term_priors()`](dot-check_term_priors.md), [`.r2_basis()`](dot-r2_basis.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md), [`bt_budget_chain()`](bt_budget_chain.md), [`bt_r2_budget()`](bt_r2_budget.md), [`bt_r2_law()`](bt_r2_law.md) |
| Name also occurs in | `src/budget-sweep.cpp`, `src/budget_sweep.h` |

## Model and estimand of a term's contribution

Given open variance $`v`$, residual scale $`\sigma`$ and training metric
$`M`$ from [`.r2_basis()`](dot-r2_basis.md), the exact law is uniform in direction in
standardized coordinates with $`\beta^\top M\beta=\sigma^2v`$.
Normal, Laplace and smooth laws target that equality in expectation
given the allocation. A closed term contributes zero.

## Derivation

**Step 1.** For the exact kernel, independent standard normal coordinates `z`
have rotation-invariant joint density. Thus $`u=z/\|z\|`$ is uniform
on the sphere, a fair sign for one column. With $`M=R^\top R`$ use

```math
\beta=\sigma\sqrt v R^{-1}u.
```

Substitution cancels both triangular factors. `norm` adds one
inside the root for the zero vector via `.r2_zero()`, leaving
the zero numerator and avoiding division by zero.
A term with meandif or orthonormal contrasts has this law for every kernel,
unless it is a smooth.

**Step 2.** For ordinary kernel cells set $`v_j`$ to the adjusted budget variance
times cell `fractions`. Use $`\beta_j=\sigma z_j\sqrt{v_j/M_{jj}}`$,
with independent standard normals or unit-variance Laplace draws
of density $`e^{-\sqrt{2}|z|}/\sqrt{2}`$. Cross terms average to zero
and $`\sum v_j=v`$.

**Step 3.** A smooth uses independent normals times
$`\sigma\sqrt{v/\mathrm{tr}(M)}`$, also in an interaction with a factor. With
exchangeable contrasts the curves of all levels then have the same law, because
$`CC^\top`$ has equal diagonal and equal off-diagonal entries. `bt_r2_sampler()` records the
corresponding coefficient maps, gates, active halves and random
loading rows per partition cell for joint updates. It returns
`NULL` unless the total and each explicit split are ungated,
untruncated Beta coordinates with a logit node or matching site.
Nonempty random leaves sharing a block require explicit rows.

## What must not change

Normalize the direction only for ordinary exact terms and for factors with
exchangeable contrasts. A Gaussian
smooth shares one scale. The priors are on the input coordinates.

## Decisions

`2026-12-31-factor-share-of-r2-priors`

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-r2-sampler.R`
* `tests/testthat/test-maths-allocation.R`

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Point masses of ordered projections

[`bt_project()`](bt_project.md) calls this after selecting rows and folding aliases.

| | |
| --- | --- |
| Function | `.structured_projection()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`.exact_dot_matrix()`](dot-exact_dot_matrix.md), [`bt_ordered_contrast()`](bt_ordered_contrast.md), [`bt_project()`](bt_project.md) |
| Referred to by | [`bt_ordered_contrast()`](bt_ordered_contrast.md), [`bt_project()`](bt_project.md) |
| Name also occurs in | `bt_project()` |

## Model and estimand of ordered projection atoms

For contrast $`w^\top\beta`$ the target is its value and membership
in a point mass, conditional on the retained row's discrete state. A
contribution constant in every remaining continuous source is atomic.

## Derivation

**Step 1.** [`bt_ordered_contrast()`](bt_ordered_contrast.md) reduces each unit. Move a constant share
coefficient from the increments in `multiplier` to the stored total.

**Step 2.** For point totals with one remaining shared simplex $`p`$, collect
reduced weights $`w_u`$ and gated totals $`t_u`$ by `split`:

```math
\sum_u t_u w_u^\top p=c^\top p,\qquad c=\sum_u t_u w_u.
```

This is constant precisely when all vertex values $`c_j`$ agree.
Use that common value or evaluate the share sum and clear the atom flag.

**Step 3.** For the other active coordinates use the linear product and require
all their masks for an atom. [`.exact_dot_matrix()`](dot-exact_dot_matrix.md) evaluates atomic rows.
This can miss atoms when products of several shared allocations cancel.

## What must not change

A complete set of increments contributes its stored total. A sampled zero
cannot establish that a contrast is fixed.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R`.

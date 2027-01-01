<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Affine coordinates of a hypothesis

Reduce one side of a comparison to a scalar function of named parameters.

| | |
| --- | --- |
| Function | `bt_affine()` in [R/expressions.R](../../R/expressions.R) |
| Refers to | [`bt_continuous_support()`](bt_continuous_support.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of an affine expression

For a parameter vector $`\theta`$, let `resolve` map each label
$`j`$ to $`a_j+w_j^\top\theta`$. Return `offset` $`a`$ and
`weights` $`w`$ such that the expression is $`a+w^\top\theta`$
for every $`\theta`$. A repeated name denotes the same coordinate.

## Derivation

**Step 1.** `visit` starts with $`(c,0)`$ for a literal and the resolved pair
for a label. Parentheses keep the pair.

**Step 2.** On the union of names, fill absent weights with zero. Distribute
addition and multiplication by a scalar through the two parts.

```math
(a,w)+(b,v)=(a+b,w+v),\qquad c(a,w)=(ca,cw).
```

**Step 3.** Subtraction uses `scale` by $`-1`$ then `add`. Division scales
by $`1/c`$ for a nonzero constant. Domain helpers can retain
extra information about terms and gates.

## What must not change

A scalar operand has no weights. Named zero weights can survive addition.
Only the offset sum uses the cancellation rule of `bt_add_constants()`
in [`bt_continuous_support()`](bt_continuous_support.md). Resolve labels without evaluating calls.

## Decisions

None recorded

## Checks

`tests/testthat/test-backend-portability.R`, `tests/testthat/test-cells.R`
and `tests/testthat/test-maths-gaussian-joint.R`.

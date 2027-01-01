<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Moving the intercept and innovations together

Propose a translation for a scalar loading and normal intercept.

| | |
| --- | --- |
| Function | `bt::Kernel::shift_intercept()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::likelihood_move()`](bt__Kernel__likelihood_move.md) |
| Referred to by | none |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the intercept shift

Condition on positive `lambda` $`\lambda`$ and other parameters.
The active intercept has prior $`\mu\sim N(m_0,1/p_0)`$ and the
$`K`$ innovations $`z_i`$ are independent standard normals.
Keep $`\mu+\lambda z_i`$ fixed during the proposal.

## Derivation

**Step 1.** Use coordinates $`(\mu,z_i+\mu/\lambda)`$. This shear has unit
determinant. A displacement $`s`$ gives
$`\mu'=\mu+s,\ z'_i=z_i-s/\lambda`$, reversed by $`-s`$.

**Step 2.** Expand the prior quadratic along the line. The conditional precision
`post_prec` and mean `post_mean` of the displacement are

```math
P=p_0+K/\lambda^2,\qquad m=\{p_0(m_0-\mu)+\sum_i z_i/\lambda\}/P.
```

**Step 3.** Draw `s` from $`N(m,1/P)`$. This conditional prior draw is prior
reversible. Apply [`Kernel::likelihood_move()`](bt__Kernel__likelihood_move.md) for the actual graph.

## What must not change

The scalar loading must stay fixed. Do not apply this conditional to
bounded intercepts or innovations with a different prior.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
* `maths/checks/sampler-maps.py`

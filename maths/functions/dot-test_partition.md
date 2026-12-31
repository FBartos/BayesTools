<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One hypothesis against a mixture of the others

Forms multiway and optional pairwise comparisons for [`bt_hypothesis()`](bt_hypothesis.md).

| | |
| --- | --- |
| Function | `.test_partition()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.evidence_error_pct()`](dot-evidence_error_pct.md), [`.test_piece()`](dot-test_piece.md), [`bt_hypothesis()`](bt_hypothesis.md) |
| Referred to by | [`bt_hypothesis()`](bt_hypothesis.md) |
| Name also occurs in | `bt_hypothesis()` |

## Model and estimand of multiway evidence

For $`K>2`$ mutually exclusive restrictions of one target on the
same event, compare each with a model assigning equal prior weight to
each of the other $`K-1`$ restricted models.

## Derivation

**Step 1.** Exclude logical regions, negated points and unconstrained sides.
Check common directions, groups and events. Compare oriented bounds
$`r/|p_l|`$ and $`l/|p_r|`$. At close point boundaries
`.exact_cross_diff()` determines the sign of
$`r|p_r|-l|p_l|`$ after positive binary rescaling, adding product
residuals near cancellation. For close region bounds in different
units check nearby doubles in both raw scales. Check simultaneous
membership on posterior rows and prior atoms too.

**Step 2.** Write $`s_j`$ for the log score from [`.test_piece()`](dot-test_piece.md). Marginalize
the discrete model choice in the denominator before taking logs.
With `peak` $`m=\max_{j\ne i}s_j`$,

```math
\log BF_i=s_i-m-\log\left[\frac1{K-1}\sum_{j\ne i}\exp(s_j-m)\right].
```

**Step 3.** `mass` stores the shifted exponentials. Its normalized values are
the derivatives of the log denominator used in [`.evidence_error_pct()`](dot-evidence_error_pct.md).
If all other scores are negative infinity their mixture has zero
evidence. Optional pairs use `.test_ratio()` in written order.

## What must not change

Equal prior weights apply to models. Neither the union's prior mass nor the mean log score gives the denominator.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
* `tests/testthat/test-maths-hypotheses.R`

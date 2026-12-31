<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bayes factors for point and region statements

Compares restrictions supplied by one model and reports their simulation errors.

| | |
| --- | --- |
| Function | `bt_hypothesis()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.evidence_error_pct()`](dot-evidence_error_pct.md), [`.test_partition()`](dot-test_partition.md), [`.test_piece()`](dot-test_piece.md) |
| Referred to by | [`.test_partition()`](dot-test_partition.md), [`.test_piece()`](dot-test_piece.md) |
| Name also occurs in | none |

## Model and estimand of a hypothesis comparison

Under the same prior, likelihood and inclusion event, compare the
marginal likelihoods of alternative $`A`$ and null $`B`$.
A lone region uses its complement as null. A lone `=`, `==` or `!=`
uses the point as null. Two explicit sides are compared in order.

## Derivation

1. [`.test_piece()`](dot-test_piece.md) gives log evidence against a common encompassing
   model. For an indicator, `.complement()` negates it, swaps prior
   masses and uses $`\log(1-q)-\log p_{\rm comp}`$. Excluding a
   continuous point leaves the encompassing law.
2. `.test_ratio()` cancels the common denominator.
   $`\log BF_{10}=s_A-s_B=\log p(y\mid A)-\log p(y\mid B)`$.
   For complementary regions this is the change in log odds.
   A zero estimated numerator or denominator gives a boundary estimate.
   Two zeros leave the ratio undefined.
3. For more than two hypotheses [`.test_partition()`](dot-test_partition.md) compares each to
   the equal mixture of the others. [`.evidence_error_pct()`](dot-evidence_error_pct.md) supplies
   the relative error. `.format_tests()` negates the log ratio for
   BF01 and exponentiates for display on the natural scale.

## What must not change

Keep the direction of evidence and the conditioning event fixed. Reuse the same point evaluation for its negation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
* `tests/testthat/test-maths-hypotheses.R`

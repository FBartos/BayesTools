<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Determinant dilution by predictor group

Supplies log weights of open models to [`bt_gate_prior()`](bt_gate_prior.md).

| | |
| --- | --- |
| Function | `bt_gate_dilution()` in [R/gate-prior.R](../../R/gate-prior.R) |
| Refers to | [`bt_gate_prior()`](bt_gate_prior.md) |
| Referred to by | [`Orthogonal::sum()`](Orthogonal__sum.md), [`bt_r2_gate_prior()`](bt_r2_gate_prior.md) |
| Name also occurs in | `.dilution_weight()`, `src/gate-dilution.cpp`, `src/jags-target.cpp` |

## Model and estimand of overlap between included predictor groups

For a model, retain active and `always` terms of the weighted design
`X`. Remove the span of `base`. Group terms by identical predictor
sets. In each group $`g`$ project out all included strict subsets of its
predictors and take an orthonormal basis $`Q_g`$ of the residual columns.
With $`Q`$ their concatenation the log weight is

```math
h=\mathrm{power}\,\log\det(Q^\top Q).
```

An empty basis has determinant one. A term deficient after projection
off the base prevents construction. If the full design needs rank
checks, at most twelve gated terms are allowed and dependent
combinations have log weight $`-\infty`$ even at power zero.

## Derivation

**Step 1.** Project out the first base column, normalize columns and check
rank. A residual relative length or smallest singular value at most
$`10^{-13}`$ indicates dependence. Ambiguous values below $`10^{-9}`$
can trigger an error. Remove remaining independent base directions.
Per-term QR preserves the spans. `reduce` drops the left singular
vectors because $`(DV^\top)^\top(DV^\top)=X^\top X`$ for an SVD.

**Step 2.** Write $`d(A)=\det(A^\top A)`$, $`X_g`$ for group columns in `basis`,
$`H_g`$ for included strict subsets and $`X_*`$ for all included columns.
In subset order the subtractions are triangular with unit diagonal.
By the Schur complement the residual Gram determinant of group $`g`$
is $`d([H_g,X_g])/d(H_g)`$. Orthonormalizing divides by this factor:

```math
\log d(Q)=\log d(X_*)-\sum_g[\log d([H_g,X_g])-\log d(H_g)].
```

**Step 3.** The native routine uses successive orthogonal residuals $`v_j`$.
QR gives $`\log d(A)=\sum_j\log\|v_j\|^2`$. Subtract `part.sum(below)`
for each present group from `all.sum(0)`, then apply `power` in R.

## What must not change

Only included subsets enter a projection. Dependence within a group
can invalidate a model, but high correlation within it alone incurs no penalty.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-maths-allocation.R`
* `tests/testthat/test-maths-allocation-gates.R`
* `maths/checks/gate-retained.wl`

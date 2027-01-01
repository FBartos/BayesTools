<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Population and weighting rule for publication

Declare the selected law that the fitting package must normalize.

| | |
| --- | --- |
| Function | `selection_model()` in [R/selection.R](../../R/selection.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the publication event

Let $`P_c`$ be the joint law of candidate results $`Y`$ given the
parameters and the realized sources $`c`$ marked `condition`. For
publication weight $`W`$ the selected law is

```math
P_c^*(dy)=W(y)P_c(dy)/Z_c,\qquad Z_c=E_{P_c}[W(Y)]>0.
```

## Derivation

**Step 1.** The three source settings specify which effects and sampling errors
to average over in $`P_c`$. Retain the others as shifts. The known
sampling error is one vector including all its covariances.

**Step 2.** For eligible indices $`I`$ with weights $`w_i`$ and publication
groups $`B`$, `weight_rule` chooses between

```math
W_{\rm product}=\prod_{i\in I}w_i,\qquad W_{\rm best}=\prod_{B:B\cap I\ne\varnothing}w_{i_B}, \quad i_B\in\arg\min_{i\in B\cap I}p_i.
```

**Step 3.** `group` stores a column name for the best rule. The product over
all indices is invariant to the partition. If all sources are fixed,
$`Z_c=W(y)`$ and any positive weight cancels.

## What must not change

Publication groups do not imply independence. Zero acceptance leaves
the law undefined. This function returns the declaration only.

## Decisions

None recorded

## Checks

`tests/testthat/test-phase-ab-contracts.R` checks the stored choices.

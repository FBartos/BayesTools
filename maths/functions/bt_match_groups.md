<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shared random effects in prediction

Identify the fitted or new group of each prediction row.

| | |
| --- | --- |
| Function | `bt_match_groups()` in [R/groups.R](../../R/groups.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of group membership

At a grouping level used in prediction, let $`u_1,\ldots,u_K`$ be the
fitted effects. Return indices $`g_i`$ so that row $`i`$ uses
$`u_{g_i}`$. An index above $`K`$ denotes one new effect shared
by exactly the rows assigned that index. The consumer draws the effects.

## Derivation

1. Match the complete tuple from `bt_group_key()` against `fitted`.
   A match keeps its index. An unmatched complete tuple needs at least
   one label in `new_groups`. Reject conflicting declarations.
2. Number distinct declared new tuples by first occurrence, starting
   at $`K+1`$. If there are $`M`$ such tuples, the $`j`$th row
   with an incomplete tuple gets $`K+M+j`$.

## What must not change

A missing column makes each tuple incomplete. Equal partial tuples
never share a new effect. Nested groups use the whole key.

## Decisions

2026-12-31-groups-in-new-data

## Checks

`tests/testthat/test-groups.R`.

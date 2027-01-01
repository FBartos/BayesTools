<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrasts of the factors of a formula

Packages call this once per formula before [`bt_design()`](bt_design.md), for fixed and random effects.

| | |
| --- | --- |
| Function | `bt_factor_contrasts()` in [R/design-R.R](../../R/design-R.R) |
| Refers to | [`.check_term_priors()`](dot-check_term_priors.md), [`bt_design()`](bt_design.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the contrast of a factor

The contrast matrix of a factor decides which parameters a prior and a left-out
term refer to. Each factor has one, in all terms.

## Derivation

1. A prior of the main effect states the contrast for which it is defined.
   That of several hypotheses has to agree.
2. A point at zero is the same model for all contrasts and states none.
3. Without such a prior use the setting of the package. Its entry for
   one factor is a statement, too, and can contradict the prior. A value for all
   factors is a default that the prior replaces.

## What must not change

The prior of an interaction sets no contrast, also where a factor has no main
effect. [`.check_term_priors()`](dot-check_term_priors.md) refuses a prior that does not fit.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-design.R`.

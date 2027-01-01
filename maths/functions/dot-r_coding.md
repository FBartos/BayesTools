<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Term-specific factor columns in R formulas

[`bt_design()`](bt_design.md) uses this layout for `formula_parsing = "R"`.

| | |
| --- | --- |
| Function | `.r_coding()` in [R/design-R.R](../../R/design-R.R) |
| Refers to | [`.design_codes()`](dot-design_codes.md), [`bt_design()`](bt_design.md) |
| Referred to by | [`bt_design()`](bt_design.md) |
| Name also occurs in | `bt_design()` |

## Model and estimand of R factor coding

With treatment contrasts the product columns of every term equal those of
`model.matrix()`. A treatment factor can encode differences from its reference
level in one term and separate levels in another. Mean-difference,
orthonormal, independent and ordered factors have the same columns in every
term, as with declared parsing.

## Derivation

**Step 1.** For axis $`v`$ and term $`t`$, the incidence of `terms()` is zero if
the axis is absent, one if R uses contrasts and two if R uses all
indicators. Without an intercept R also has indicators for the first factor in
term order, whatever its contrast.

**Step 2.** With the matrix $`C_v`$ of [`.design_codes()`](dot-design_codes.md) for the contrast of the
factor, the entry at level $`\ell`$ is

```math
a_{vtj}(\ell)=1[\ell=j]\quad\text{for treatment factors with code 2},\qquad a_{vtj}(\ell)=C_v[\ell,j]\quad\text{otherwise}.
```

Thus `1 + f:x` has the slope of every level of a treatment factor.

**Step 3.** Append each required matrix once to `codes`. `positions` selects its
columns per term and `promoted` lists the factors with a changed contrast.

## What must not change

Parsing changes treatment factors only. A prior, an argument or a default
sets the contrast before the formula is read. An enforced factor that R would
expand does not pass this expansion to another factor. Prediction retains
the selected positions even when a level disappears.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-design-R.R`.

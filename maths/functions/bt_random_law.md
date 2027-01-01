<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Priors of reported random coefficients

Maps the declared laws of a random block to the quantities of
[`bt_random_coefficients()`](bt_random_coefficients.md) for tests and prior plots.

| | |
| --- | --- |
| Function | `bt_random_law()` in [R/coefficient-coding.R](../../R/coefficient-coding.R) |
| Refers to | [`bt_derived_law()`](bt_derived_law.md), [`bt_random_coefficients()`](bt_random_coefficients.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of projected priors

For an SD of one unit return the SD component $`\sigma_j`$ of the plan and the factor
$`\|w\|`$ of the reported SD $`\sigma_j\|w\|`$. For correlations consider a
$`p`$-column LKJ law of shape $`\eta`$ in which the columns of each factor form an
identity block. The targets are the signed correlation of two linear combinations
without a common unit and the multiple correlation $`T=\|r\|`$ of such a
combination with $`k`$ others.

## Derivation

1. The joint density does not depend on the order of the columns. Put the
   factor and then the coefficient first. In vine order write $`r_j=z_j\prod_{h<j}\sqrt{1-z_h^2}`$. The independent
   partial correlations have densities proportional to
   $`(1-z_j^2)^{\eta+(p-j-1)/2-1}`$. The triangular Jacobian
   $`\prod_j(1-z_j^2)^{(k-j)/2}`$ divides the joint density. Since
   $`1-r^\top r=\prod_j(1-z_j^2)`$, the density on the unit ball is
   proportional to $`(1-r^\top r)^{b-1}`$, $`b=\eta+(p-k-1)/2`$.
2. Radial integration gives $`T^2\sim\mathrm{Beta}(k/2,b)`$.
3. The density depends on the length of $`r`$ only, so a projection on any
   unit vector has the law of one coordinate, $`2U-1`$ with
   $`U\sim\mathrm{Beta}(a,a)`$, $`a=\eta+(p-2)/2`$.
4. Integrating out a column of a unit adds 1/2 to the shape, as for other columns. The
   directions of different units therefore act as independent uniform directions in
   $`p+2\eta-1`$ dimensions. A combination of some of them is again a uniform direction
   that is independent of the others, whatever the SDs are. Steps 2 and 3
   hold for it with $`k`$ the rank of `right`.
5. Two coefficients without an LKJ law have a scalar correlation. The signs of
   the weights reverse it. Its absolute value is uniform on $`[0,1]`$ for a
   uniform law on $`[-1,1]`$, and a point stays a point.
6. All other quantities depend on the ratio of SDs. Their laws come from
   [`bt_derived_law()`](bt_derived_law.md) with the SDs of the package.

## What must not change

Use the coefficient dimension $`p`$ for the LKJ law and $`k`$ for the
radial law. Two quantities with a common unit have no law that is free of the SDs.

## Decisions

`2026-10-30-centered-factors-are-exchangeable-units`,
`2027-01-01-two-modes-of-factor-summaries`,
`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-coefficient-coding.R`,
`research/converted-random-effects` of BayesToolsVerse

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Order of prior mass near zero

Classifies the behavior of a coefficient, an SD or a share near zero, before
products and for tests at zero.

| | |
| --- | --- |
| Function | `bt_zero_order()` in [R/laws.R](../../R/laws.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.budget_factor_orders()`, `.budget_share_density()`, `.budget_zero_orders()`, `.order_at_one()`, `.removed_density()`, `.removed_residual()`, `.total_ends()` |

## Model and estimand of the prior order at zero

For a law without a point at zero, return

```math
a=\lim_{\epsilon\downarrow0}\frac{\log P(|X|<\epsilon)}{\log\epsilon},
```

so that a density behaves as $`|x|^{a-1}`$ up to logarithmic factors. Use
infinity for support away from zero or decay faster than any power.
A point at zero returns one, a flag. Callers treat its probability separately.

## Derivation

1. A positive finite density at zero gives order one. The gamma shape and the first
   beta or beta-prime shape give $`a`$ after factoring out $`x^{a-1}`$.
2. The density of a moment prior of order $`k`$ contains $`(x-\mu)^{2k}`$,
   hence order $`2k+1`$ for location $`\mu=0`$. An inverse-moment prior
   vanishes faster than any power at its location. With another location both
   have a positive density at zero.
3. Lognormal, inverse gamma and inverse chi densities vanish faster than any power.
   Other laws use the finite log density at zero.
4. The smallest component order dominates a mixture. An improper kernel returns
   zero, for $`dx/x`$. A structured law returns infinity because it is not
   assessed. `.budget_zero_order()` gives the order in a divided total.

## What must not change

Order one does not give the value of the density, and infinity for a
structured law is not a statement about it.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`

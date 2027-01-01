<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale and innovation moves

Move along a scale orbit, then check the full likelihood.

| | |
| --- | --- |
| Function | `bt::Kernel::rescale()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::exchange_move()`](bt__Kernel__exchange_move.md), [`bt::Kernel::likelihood_move()`](bt__Kernel__likelihood_move.md), [`bt::Kernel::line()`](bt__Kernel__line.md) |
| Referred to by | [`bt::Kernel::exchange_move()`](bt__Kernel__exchange_move.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the scale transformation

Let `a` be the positive scale and $`z`$ the `K` innovations. In
a split model `ws` $`w`$ is `rho` or its complement. For the prior
slice, require independent scale and share priors conditional on the
other nodes and standard normal innovations. Preserve the posterior,
including the density in the original scale and share coordinates.

## Derivation

**Step 1.** With `c` $`=e^u`$, set $`z'=z/c`$. Without a split set
$`a'=ac`$. With a split hold $`a^2(1-w)`$ fixed and multiply
$`a^2 w`$ by $`c^2`$. Thus

```math
d=1-w+wc^2,\qquad a'=a\sqrt d,\qquad w'=wc^2/d.
```

**Step 2.** Invert with $`-u`$. The unsplit determinant is $`c^{1-K}`$.
With a split the scale and share determinant is
$`\sqrt d\,c^2/d^2`$. Complementing the share twice leaves the
absolute value unchanged. Multiplying by $`c^{-K}`$ gives

```math
\log J=(2-K)u-3\log a'+3\log a.
```

**Step 3.** `log_f` adds the scalar log priors, $`-\|z\|^2/(2c^2)`$
and `jac`, dropping the constant $`3\log a`$. Slice in `u` by
randomized stepping out and shrinkage as in [`Kernel::line()`](bt__Kernel__line.md). The
group law makes translation of the origin add only a constant to
the log density. Apply [`Kernel::likelihood_move()`](bt__Kernel__likelihood_move.md).

**Step 4.** For undeclared sharing, an inactive share or nonstandard innovations,
use a symmetric normal `t` with the unsplit transformation. Accept
with the full log posterior difference plus $`(1-K)t`$, using
[`Kernel::exchange_move()`](bt__Kernel__exchange_move.md) for a paired likelihood.

## What must not change

Apply the share floor to both endpoints of this extra move only.
It must not bound the model or the ordinary slice. Retain the prior
ratio for the symmetric step even when the likelihood is constant.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
* `maths/checks/sampler-maps.py`

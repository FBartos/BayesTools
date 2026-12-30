<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sum of truncated standard normals

Supplies the probit update in [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md).

| | |
| --- | --- |
| Function | `bt::reduced::truncated_sum()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Referred to by | [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Name also occurs in | `src/latent_rows.h` |

## Model and estimand of the latent probit residual sum

Given `count` $`n`$ outcomes with one sign, draw the sum of
$`n`$ independent standard normals restricted to $`Z>b`$
for `bound` $`b`$. Each has density $`\varphi(z)/\Phi(-b)`$
above the bound. The empty sum is zero.

## Derivation

**Step 1.** Up to 100 terms, reject normals below the bound for $`b<0.3`$.
Otherwise propose $`b+\mathrm{Exp}(r)`$ with
$`r=(b+\sqrt{b^2+4})/2`$. Dividing the target by the exponential
density gives acceptance probability $`\exp[-(z-r)^2/2]`$ after
removing its maximum. Compare with an independent exponential.

**Step 2.** For larger sums, integration by parts gives mean `h`
$`=\varphi(b)/\Phi(-b)`$, second moment $`1+bh`$ and third
moment $`(b^2+2)h`$ per term. Hence the variance per term and
skewness of the sum are

```math
v=1+bh-h^2,\qquad \gamma=\frac{h(2h^2-3bh+b^2-1)}{\sqrt{nv^3}}.
```

**Step 3.** A unit-rate gamma of shape $`A`$ has skewness $`2/\sqrt A`$.
Set `shape` $`A=4/\gamma^2`$ and return $`nh+\sqrt{nv}\,z`$
using the standardized gamma, or a standard normal for $`A\ge10^8`$.

## What must not change

The large-sum approximation applies separately to successes and failures.
It does not reproduce the full truncated law.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`

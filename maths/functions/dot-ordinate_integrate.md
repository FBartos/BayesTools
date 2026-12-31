<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Full or partial conditional kernel mass

Supplies row normalizers and integration diagnostics to [`bt_ordinate()`](bt_ordinate.md).

| | |
| --- | --- |
| Function | `.ordinate_integrate()` in [R/ordinate-control.R](../../R/ordinate-control.R) |
| Refers to | [`bt_ordinate()`](bt_ordinate.md) |
| Referred to by | [`bt_ordinate()`](bt_ordinate.md) |
| Name also occurs in | `bt_ordinate()` |

## Model and estimand of a row integral

Given a posterior draw of the nuisance state $`u`$, let
$`q_u`$ be the nonnegative conditional kernel on the focal axis.
For the support or one of its pieces return
$`\log Z`$, where $`Z=\int_l^h q_u(t)\,dt`$.
Only a piece may have zero mass.

## Derivation

**Step 1.** With center $`c`$ (`x`) and positive `scale` $`s`$, take
$`F=\arctan`$ or the logistic CDF. Set

```math
a=F((l-c)/s),\qquad d=F((h-c)/s)-a,\qquad u'=a+dv,\quad 0<v<1.
```

The inverse and its derivative in the two charts are

```math
t=c+s\tan u',\qquad dt/dv=sd/\cos^2 u',
```

```math
t=c+s\log[u'/(1-u')],\qquad dt/dv=sd/[u'(1-u')].
```

Thus `base` adds `log_ws_all` and `jacobian` to `log_q`.

**Step 2.** On $`P`$ equal panels the two rules in `.gk15_rule` share nodes.
For unit nodes $`v_j`$ with weights $`w_j`$, evaluate

```math
\widehat Z=\sum_{k=0}^{P-1}\sum_j\frac{w_j}{P}q_u(t(v_{kj}))\,t'(v_{kj}),\qquad v_{kj}=(k+v_j)/P.
```

Accumulate each sum relative to its largest term. `top_f` plus
the log of `total_f` gives the Kronrod log mass.

**Step 3.** Compare Kronrod and Gauss masses by $`|Z_{15}/Z_7-1|`$.
A node carrying more than one quarter of the fine mass, a rounded
finite boundary or an unresolved rule can flag infinite error.
On pieces, matching zeros count as zero error and dominance alone
is tolerated when discrepancy is below $`10^{-3}`$.

**Step 4.** A supplied point budget sets a minimum. Automatic refinement starts
at four panels for qCMDE or two for IWMDE, retries flagged rows
at eight and then at least sixteen, and can double again to check
a mass jump. The method affects precision, never the integral.

## What must not change

Keep both tails and the factor $`sd/P`$. The embedded discrepancy
is a diagnostic. Both rules can miss the same mode.

## Decisions

None recorded

## Checks

`maths/checks/conditional-ordinates.wl` and `tests/testthat/test-maths-draws.R`

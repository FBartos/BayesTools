<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location coefficients given the predictor

Update a linear combination of fixed effects and compensating random effects.

| | |
| --- | --- |
| Function | `bt::EffectMoves::translate()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::Loading::lift()`](bt__Loading__lift.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `src/effect-moves.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp`, `src/vector_math.h` |

## Model and estimand of location coefficients given the predictor

Given the predictor and other parameters, the changing factors are the
independent priors $`\beta\sim N(m,P^{-1})`$, $`z\sim N(0,I)`$ and any
inclusion probability. The design action of `C` equals the random action of
`H` constructed by [`Loading::lift()`](bt__Loading__lift.md).

## Derivation

**Step 1.** Move to $`(\beta+Cd,z-Hd)`$. At fixed directions this translation
preserves the predictor and has constant volume. For a whole gate first
absorb the included coefficients into `z`, so the reference has zero
contribution.

**Step 2.** Stack `M` and `rhs` so the prior log kernel is
$`-\|\mathrm{rhs}-Md\|^2/2`$.

```math
M=\begin{pmatrix}H\\P^{1/2}C\end{pmatrix},\qquad \mathrm{rhs}=\begin{pmatrix}z\\P^{1/2}(m-\beta)\end{pmatrix}.
```

**Step 3.** Orthogonalize the columns. For upper triangular factor `Q` and projected
right side `y`, draw $`d=Q^{-1}(y+\epsilon)`$ with standard normal
noise.

**Step 4.** For a whole gate, integrating the open slab adds $`\|y\|^2/2-\log|\det Q|+\log|\det P|/2-m^\top Pm/2`$ to the prior log odds. Draw the gate with
these odds. A closed gate refreshes its inactive slab from the prior.

## What must not change

Retain the prior mean terms. Never switch a partial direction as if it
spanned the whole term.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`

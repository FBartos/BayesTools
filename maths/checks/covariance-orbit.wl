(* Compare the free correlations to the canonical partials for three axes. *)
partials = {x, y, z};
correlations = {x, y, x y + z Sqrt[1 - x^2] Sqrt[1 - y^2]};
jac = Det[D[correlations, {partials}]];
gram = {{1, x, y}, {x, 1, Last[correlations]}, {y, Last[correlations], 1}};
vine = FullSimplify[jac == Sqrt[1 - x^2] Sqrt[1 - y^2] &&
  Det[gram] == (1 - x^2) (1 - y^2) (1 - z^2), -1 < x < 1 && -1 < y < 1];

(* Compound symmetry, including a negative admissible correlation. *)
factor = {{1, 0, 0}, {h, Sqrt[1 - h^2], 0},
  {h, h Sqrt[(1 - h)/(1 + h)], Sqrt[(1 - h) (1 + 2 h)/(1 + h)]}};
cs = FullSimplify[factor.Transpose[factor] ==
  (1 - h) IdentityMatrix[3] + h ConstantArray[1, {3, 3}], -1/2 < h < 1];

(* Orbit density from independent beta densities in r and s. *)
s = Exp[t]/(1 + Exp[t]);
r = Exp[w]/(s + Exp[w]);
jacobian = Det[D[{r, s}, {{w, t}}]];
change = FullSimplify[jacobian == r (1 - r) s (1 - s), Element[{t, w}, Reals]];
(* For a = i + e, the density in u = exp(t), relative to a scaled
   beta prime kernel, must be independent of u. Check log derivatives. *)
open = u/(1 + u);
total = p (1 + u)/(p + u);
score = D[i Log[open] + e Log[1 - open] + a Log[total] + b Log[1 - total], u];
direct = Together[(score /. a -> i + e) - 1/u -
  D[(i + b - 1) Log[u] - (i + b + e) Log[p + u], u]] === 0;
linear = (i - a) (1 - p) + (i + b - e) p;
constant = (i + b) p;
mode = Together[u (1 + u) (p + u) score + e u^2 - linear u - constant] === 0;
curvature = e open + (a + b) total (1 - total) (1 - open)^2;
width = Together[-u D[u score, u] - curvature - open u score] === 0;

(* Invert a selected contribution at a fixed retained fraction. Compare
   the integrated uniform-total law with the conditional density. *)
cdf = Integrate[Boole[v f/(1 - v + v g) < q], {v, 0, 1},
  Assumptions -> 0 < f < g < 1 && 0 < q < f/g];
slope = FullSimplify[D[cdf, q] == f/(f + q (1 - g))^2,
  0 < f < g < 1 && 0 < q < f/g];
results = {"vine" -> vine, "compound symmetry" -> cs, "orbit Jacobian" -> change,
  "direct ratio" -> direct, "mode" -> mode, "curvature" -> width, "retained slope" -> slope};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]

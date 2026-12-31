(* Exact targets for test-maths-allocation-gates.R. The intercept changes the
   Gram determinant, and the two nonempty model sizes have unequal mass. *)
x = {-1, 0, 1, 1, 2, 3};
z = {-2, 0, -1, 2, 1, 0};
center[v_] := v - Mean[v];
det[u_, v_] := 1 - (u.v)^2/((u.u) (v.v));
mass[k_] := Integrate[p^k (1 - p)^(2 - k) PDF[BetaDistribution[2, 4], p], {p, 0, 1}];
weights = {mass[1], mass[1], mass[2] det[center[x], center[z]]^2};
gates = weights/Total[weights] == {64, 64, 27}/155;

(* Given r, the length of the interval of retained shares satisfying
   r s/(1-r+r s) < q is one below q and q (1-r)/(r (1-q)) above. *)
cdf = Integrate[3 r^2, {r, 0, q}] +
  Integrate[3 r^2 q (1 - r)/(r (1 - q)), {r, q, 1}, Assumptions -> 0 < q < 1];
retained = FullSimplify[cdf == q (1 + q)/2 && D[cdf, q] == 1/2 + q, 0 < q < 1];
Print[{"projected gates" -> gates, "retained fraction" -> retained}];
Exit[If[TrueQ[gates && retained], 0, 1]]

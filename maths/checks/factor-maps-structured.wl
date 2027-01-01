(* The ordered bridge uses logits of two independent fractions.
   Compare its density with a Dirichlet(2,3,4) in the first two shares. *)
$HistoryLength = 0;
v = 1/(1 + Exp[-x]);
w = 1/(1 + Exp[-y]);
shares = {v, (1 - v) w, (1 - v) (1 - w)};
jac = Det[Outer[D, Take[shares, 2], {x, y}]];
simplex = Gamma[9]/(Gamma[2] Gamma[3] Gamma[4]) (Times @@ (shares^{1, 2, 3}));
logitDensity[u_, a_, b_] := u^a (1 - u)^b/Beta[a, b];
bridge = logitDensity[v, 2, 7] logitDensity[w, 3, 4];

(* Integrate the Gaussian scale mixture at radius r in units of the
   global scale. The gamma power and normal determinant leave v^(-1/2). *)
kernel = Integrate[Exp[-(t + r^2/t)/2]/Sqrt[t], {t, 0, Infinity}, Assumptions -> r > 0];
mixture[d_] := kernel/((2 Pi)^(d/2) 2^((d + 1)/2) Gamma[(d + 1)/2]);
(* Normalize the radial density directly using sphere area. *)
radial[d_] := Exp[-r]/((2 Pi^(d/2)/Gamma[d/2]) Integrate[u^(d - 1) Exp[-u], {u, 0, Infinity}]);
checks = {
  "simplex logit determinant" -> SameQ[Together[jac - (Times @@ shares)], 0],
  "ordered bridge density" -> SameQ[Together[bridge - simplex jac], 0],
  "normalized group lasso" -> And @@ Table[TrueQ[FullSimplify[mixture[d] == radial[d], r > 0]], {d, 1, 4}]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

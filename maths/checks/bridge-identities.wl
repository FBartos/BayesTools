(* Inverse support maps, a normalized beta prior and the Warp-III integral. *)
logistic[z_] := 1/(1 + Exp[-z]);
interval = lo + (hi - lo) logistic[z];
jac = (hi - lo) logistic[z] logistic[-z];
beta = u (1 - u)^2/Beta[2, 3];
logitDensity = logistic[z]^2 logistic[-z]^3/Beta[2, 3];
joint[x_] := 2 x^2 + x + 1;
pull[z_] := joint[lo + (hi - lo) logistic[z]] (hi - lo) logistic[z] logistic[-z];
(* On [-1,3], z = 2 + 3w. Integrate both signs in whitened units. *)
warped = (3 (pull[2 + 3 w] + pull[2 - 3 w])/2 /. {lo -> -1, hi -> 3});

(* A finite target with an uncovered state and a proposal-only state.
   The rows below are the population probabilities, not simulated draws. *)
f = {2, 5, 1, 0};
q = {1/4, 0, 1/2, 1/4};
p = f/Total[f];
ratio = 3/2;
left = ratio f/(ratio f + t q);
right = 1 - left;
residual = Log[q.left] - Log[p.right] - Log[ratio];
slope = q.(left right)/(q.left) + p.(left right)/(p.right);
checks = {
  "upper and lower" -> (D[{lo + Exp[z], hi - Exp[z]}, z] == {Exp[z], -Exp[z]}),
  "interval" -> Simplify[D[interval, z] == jac],
  "beta log odds" -> Simplify[((beta /. u -> logistic[z]) D[logistic[z], z]) == logitDensity],
  "warped mass" -> (Integrate[warped, {w, -Infinity, Infinity}] == Integrate[joint[x], {x, -1, 3}]),
  "fixed point" -> Simplify[(residual /. t -> Total[f]) == 0],
  "log evidence slope" -> (Together[t D[residual, t] + slope] === 0)
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

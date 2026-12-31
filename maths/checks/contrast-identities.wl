(* Outer contact in .convolve_pair(). For X,Y independent Beta(1/2,1),
   condition on X in 2 X + 3 Y = h. For 0 < h < 2 the upper bounds are inactive. *)
contact = Integrate[1/(2 Sqrt[x]) 1/(2 Sqrt[(h - 2 x)/3]) / 3,
                    {x, 0, h/2}, Assumptions -> 0 < h < 2];
touch = Beta[1/2, 1/2] / (4 Sqrt[2] Sqrt[3]);

(* U = X Y for independent Beta(2,2) and Beta(1,2). Integrate in X
   on the product scale, then compare with the factored log convolution. *)
product = Integrate[6 x (1 - x) 2 (1 - u/x) / x, {x, u, 1},
                    Assumptions -> 0 < u < 1];
phi1[t_] := 2 (1 - Exp[-t])/t;
phi2[t_] := 6 Exp[-t] (1 - Exp[-t])/t;
remainder = Integrate[Cancel[w (1 - w) phi1[s w] phi2[s (1 - w)]],
                      {w, 0, 1}, Assumptions -> s > 0];
logCoordinate = Exp[-s] s^3 remainder;
original = Exp[s] logCoordinate;

results = {
  "outer contact" -> TrueQ[FullSimplify[contact == touch, 0 < h < 2]],
  "negative log density" -> TrueQ[FullSimplify[logCoordinate == Exp[-s] (product /. u -> Exp[-s]), s > 0]],
  "product density" -> TrueQ[FullSimplify[original == (product /. u -> Exp[-s]), s > 0]]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]

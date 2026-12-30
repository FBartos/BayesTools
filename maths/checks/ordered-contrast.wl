(* Exact checks for the ordered projection and product integrals. *)
ClearAll["Global`*"];

(* Dirichlet(2,1,3) on the triangle. Check the stick Jacobian and
   the second moment of the projection with weights -1,1,2. *)
joint[x_, y_] := 60 x (1 - x - y)^2;
projection[x_, y_] := -x + y + 2 (1 - x - y);
triangle = Integrate[joint[x, y] projection[x, y]^2, {x, 0, 1}, {y, 0, 1 - x}];
sticks = u (1 - u)^3 (1 - z)^2 / (Beta[2, 4] Beta[1, 3]);
moment = Integrate[sticks projection[u, (1 - u) z]^2, {u, 0, 1}, {z, 0, 1}];
(* Integrating w_i w_j raises the corresponding Dirichlet shapes.
   For c = {-1,1,2}, alpha.c = 5 and Sum[alpha_i c_i^2] = 15. *)
expectedMoment = (5^2 + 15)/(6 (6 + 1));
jacobian = Det[D[{u, (1 - u) z}, {{u, z}}]];

(* L = -3 T U, T uniform on [1,2], U Beta(2,3). Differentiate the
   probability below x by conditioning on T. Compare at x = -1
   with the density conditional on U over its active interval. *)
share[u_] := 12 u (1 - u)^2;
below = Integrate[Integrate[share[u], {u, -x/(3 t), 1}], {t, 1, 2}];
density = Integrate[share[u]/(3 u), {u, 1/6, 1/3}];

(* L = 3 T U with T Beta(1,1/2), U Beta(2,1/2).
   At x = 3(1-d) set u = 1-d w in the product integral.
   After cancellation the integrand is bounded by 1/(8 Sqrt[w(1-w)]). *)
integrand = d (3 u/(4 Sqrt[1-u])) (1/(2 Sqrt[1-(1-d)/u]))/(3 u) /. u -> 1-d w;
limit = Limit[FullSimplify[integrand, 0 < d < 1 && 0 < w < 1], d -> 0,
              Direction -> "FromAbove", Assumptions -> 0 < w < 1];
corner = Integrate[limit, {w, 0, 1}];
formula = Beta[1/2, 1/2]/(3 Beta[2, 1/2] Beta[1, 1/2]);

results = {
  "stick density" -> (Expand[jacobian joint[u, (1-u) z] - sticks] === 0),
  "projected moment" -> (triangle == expectedMoment && moment == expectedMoment),
  "signed density" -> ((D[below, x] /. x -> -1) == density),
  "corner limit" -> (FullSimplify[corner - formula] === 0)
};
Print[results];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]

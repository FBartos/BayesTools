(* The original predictor and the joint measure of a centered auxiliary,
   an improper scale and a bounded slope. Run with math -script. *)
same[lhs_, rhs_] := TrueQ[FullSimplify[lhs == rhs, s > 0 && r > 0 && hi > lo &&
  Element[{s, r, hi, lo, t, v, z, x, y, c, k, m, b, d, h, a0}, Reals]]];

(* A common multiplier on the slope and its interaction with a second
   centered variable can be zero. Do not divide any input by m. *)
fitted = a0 + m (b (x - c)/s + d (y - k)/r + h (x - c) (y - k)/(s r));
shift = a0 + m (-b c/s - d k/r + h c k/(s r));
inputs = {b/s - h k/(s r), d/r - h c/(s r), h/(s r)};
original = shift + m inputs.{x, y, x y};

(* t is the log scale, v the bounded slope's log odds, z the innovation.
   The physical mean depends on the slope. Differentiate the full map. *)
tau = Exp[t];
p = 1/(1 + Exp[-v]);
slope = lo + (hi - lo) p;
mu = a0 + slope x;
u = mu + tau z;
jac = Det[D[{tau, slope, u}, {{t, v, z}}]];
phi[q_] := Exp[-q^2/2]/Sqrt[2 Pi];
factor = Exp[slope];
physical = (factor/tau) (1/(hi - lo)) phi[(u - mu)/tau]/tau;
bridge = factor p (1 - p) phi[z];

checks = {
  "shift and slope units" -> same[Expand[fitted], Expand[original]],
  "positive inverse determinant" -> same[jac, tau^2 (hi - lo) p (1 - p)],
  "joint measure with prior factor" -> same[physical jac, bridge],
  "detect a repeated scale density" -> !same[physical jac, bridge/tau]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

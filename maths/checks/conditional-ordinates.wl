(* Conditional normalizers, proposal weights and Gaussian mixtures. *)
$MaxExtraPrecision = 100;
zero[e_, assumptions_:True] := TrueQ[FullSimplify[e == 0, assumptions]];

(* X on [0,1], T = 2 - 3 X. Compare the derivative of the CDF
   with the posterior expectation of the IWMDE term for w(x) = 2 x. *)
q[x_] := 1 + x;
mass = Integrate[q[x], {x, 0, 1}];
z = (2 - t)/3;
cdf = Integrate[q[x], {x, z, 1}, Assumptions -> -1 < t < 2]/mass;
iw = Integrate[q[x]/mass (2 x) q[z]/(3 q[x]), {x, 0, 1}];

(* Differentiate the two integration maps and the bounded proposal map. *)
u = lo + width v;
charts = {
  "tangent" -> zero[D[c + s Tan[u], v] - s width/Cos[u]^2],
  "logistic" -> zero[D[c + s Log[u/(1 - u)], v] - s width/(u (1 - u))],
  "bounded proposal" -> zero[D[Log[(x - l)/(h - x)], x] - (h - l)/((x - l) (h - x))]};

(* A scalar likelihood kernel times a proper Normal prior. Compare
   direct integration to the temporary flat fit plus its correction. *)
phi[x_, m_, variance_] := Exp[-(x - m)^2/(2 variance)]/Sqrt[2 Pi variance];
assumptions = a > 0 && v0 > 0 && Element[{b, m}, Reals];
joint = Integrate[Exp[-a x^2/2 + b x] phi[x, m, v0], {x, -Infinity, Infinity},
  Assumptions -> assumptions];
flat = Exp[b^2/(2 a)]/Sqrt[a];
corrected = flat Sqrt[2 Pi] phi[b/a, m, v0 + 1/a];

(* Bayes' rule for Laplace precision and both branches of the sampler. *)
prior = Exp[-1/(2 p)]/(2 p^2);
posterior = phi[d, 0, 1/p] prior/(Exp[-d]/2);
ig = Exp[-(d p - 1)^2/(2 p)]/Sqrt[2 Pi p^3];
y = (d p - 1)^2/(2 p);
branch = Exp[-y]/Sqrt[Pi y] Abs[D[y, p]]/(1 + d p);
results = Join[charts, {
  "conditional density" -> zero[D[cdf, t] - q[z]/(3 mass)],
  "importance identity" -> zero[D[cdf, t] - iw],
  "flat correction" -> zero[joint - corrected, assumptions],
  "Laplace precision" -> zero[posterior - ig, p > 0 && d > 0],
  "small root" -> zero[branch - ig, p > 0 && 0 < d p < 1],
  "large root" -> zero[branch - ig, p > 0 && d p > 1]}];
Scan[Print[#] &, results];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]

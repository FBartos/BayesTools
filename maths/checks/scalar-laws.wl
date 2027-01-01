(* Check changes of variable in R/laws.R, gate mass in R/budget.R
   and the correlation display map in R/plot-axes.R. *)
$HistoryLength = 0;
positive = x > 0 && t > 0 && r > 0 && a > 0 && b > 0;
same[u_, v_] := TrueQ[FullSimplify[u == v, positive]];
gamma[g_, shape_, rate_] := rate^shape g^(shape - 1) Exp[-rate g]/Gamma[shape];

(* Each nonlocal radius has two equiprobable signs. Compare the
   change of variable with the kernel used for either physical side. *)
side[g_, m_] := same[gamma[g, a, 1] Abs[D[g, x]]/2,
                      m g^a Exp[-g]/(x Gamma[a])];
precision = x^(-2);
oddsInverse = x/(t + x);
ratio = x b/(t a);
prime = (x/t)^(a - 1)/(t Beta[a, b] (1 + x/t)^(a + b));
p = 1/(1 + Exp[-z]);
ell = a Log[a/t] - LogGamma[a] + (a - 1) Log[x] - a x/t;

(* A truncated Beta(3,2) gate. Integrate the defining expectation
   independently of the shape-shift formula. *)
mass[n_] := Integrate[x^(n - 1) (1 - x)/Beta[n, 2], {x, 3/5, 9/10}];
gate = Integrate[x x^2 (1 - x), {x, 3/5, 9/10}]/
       Integrate[x^2 (1 - x), {x, 3/5, 9/10}];

checks = {
  "moment" -> side[x^2/(2 t), 1],
  "inverse moment" -> side[(t/x^2)^r, r],
  "inverse chi" -> same[gamma[precision, a, b] Abs[D[precision, x]],
                         2 b^a Exp[-b/x^2]/(Gamma[a] x^(2 a + 1))],
  "beta prime" -> same[PDF[BetaDistribution[a, b], oddsInverse] D[oddsInverse, x], prime],
  "scaled F" -> same[PDF[FRatioDistribution[2 a, 2 b], ratio] D[ratio, x], prime],
  "logit beta" -> same[p^(a - 1) (1 - p)^(b - 1) D[p, z], p^a (1 - p)^b],
  "gamma shape" -> same[-D[ell, {a, 2}], PolyGamma[1, a] - 1/a],
  "gate" -> same[gate, 3 mass[4]/(5 mass[3])],
  "Fisher" -> same[D[ArcTanh[x], x], 1/(1 - x^2)],
  "bounded logit" -> same[D[Log[(x - m)/(1 - x)], x], (1 - m)/((x - m) (1 - x))],
  "d to r" -> same[1/D[x/Sqrt[x^2 + 4], x], (x^2 + 4)^(3/2)/4]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

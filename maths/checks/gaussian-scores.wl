(* Exact changes of variables for the shape ordinate, the group score and
   the beta logit. All normal densities here include the normalizer. *)
zero[x_] := TrueQ[FullSimplify[x] == 0];
phi[x_] := Exp[-x^2/2]/Sqrt[2 Pi];
(* One negative binomial observation with y = 1 and mean 2. *)
lik[a_] := 2 (a/(a + 2))^(a + 1);
prior[a_] := 2 a/15; (* 1 < a < 4 *)
node = 3^(u + 1/5);
shape = Assuming[Element[u, Reals],
  FullSimplify[PDF[NegativeBinomialDistribution[node, node/(node + 2)], 1] *
    prior[node] D[node, u] - lik[node] prior[node] node Log[3]]];
(* Independently integrate an ordinate with an elementary normalizer:
   t density at its location, with prior proportional to its reciprocal. *)
student[a_] := Gamma[(a + 1)/2]/(2 Sqrt[Pi a] Gamma[a/2]);
flat = FullSimplify[PDF[StudentTDistribution[0, 2, a], 0]/student[a], a > 0];
onShape = Integrate[flat, {a, 1, 4}];
onLog = Integrate[Exp[x], {x, 0, Log[4]}];
(* Integrating a conditional normal with Gamma(2,2) precision recovers
   the Student row with four degrees of freedom at any real residual. *)
mix = Integrate[phi[e Sqrt[w]/2] Sqrt[w]/2 * 4 w Exp[-2 w],
                {w, 0, Infinity}, Assumptions -> Element[e, Reals]];
row = PDF[StudentTDistribution[0, 2, 4], e];
(* A logit row with three trials, using the PG(3,0) Laplace transform. *)
sigmoid = Exp[x]/(1 + Exp[x]);
bin = 3 sigmoid^2 (1 - sigmoid);
augmented = 3 Exp[x/2]/(8 Cosh[x/2]^3);

(* A probit group with opposite slopes. Verify the transformed integrand
   pointwise and integrate the normal weight after completing a square. *)
center = {1/4, -1/2};
lower = {{2, 0}, {1/3, 3/2}};
scale = Inverse[Transpose[lower]];
t = {t1, t2};
z = center + scale.t;
rows = CDF[NormalDistribution[], 1 + z[[1]]] CDF[NormalDistribution[], z[[2]] - z[[1]]];
jac = Det[Outer[D, z, t]];
direct = rows Times @@ (phi /@ z) jac;
changed = rows Times @@ (phi /@ t) Exp[(t.t - z.z)/2]/Times @@ Diagonal[lower];
nodes = {-Sqrt[3], 0, Sqrt[3]};
weight[x_] := 1/(1 + x^2 + (x^2 - 1)^2/2);
moments = Table[Integrate[x^j phi[x], {x, -Infinity, Infinity}] ==
  Sum[weight[q] q^j, {q, nodes}], {j, 1, 5}];
(* Integrate two independent gamma densities after X = p r, Y = (1-p) r. *)
p = Exp[x]/(1 + Exp[x]);
density = Integrate[(v r) (1 - v)^2 r^2 Exp[-r] r/2, {r, 0, Infinity}];
beta = (density /. v -> p) D[p, x];
checks = {
  "negative binomial log panel" -> zero[shape],
  "Student scale and shape integral" -> TrueQ[flat == 1 && onShape == onLog == 3],
  "Student augmentation" -> TrueQ[FullSimplify[mix == row, Element[e, Reals]]],
  "logit augmentation" -> zero[TrigToExp[augmented] - bin],
  (* The Jacobian alone cannot distinguish the two triangular solves. *)
  "group curvature" -> TrueQ[
    Transpose[scale].lower.Transpose[lower].scale == IdentityMatrix[2]],
  "group Jacobian and normal weights" -> zero[direct - changed],
  "Hermite moments" -> TrueQ[Total[weight /@ nodes] == 1 && And @@ moments],
  "beta logit density" -> zero[beta - Exp[2 x]/((1 + Exp[x])^5 Beta[2, 3])],
  "logistic branches" -> zero[Exp[x]/(1 + Exp[x]) - 1/(1 + Exp[-x])],
  "log logistic" -> zero[Exp[x - Log[1 + Exp[x]]] - 1/(1 + Exp[-x])],
  "normal lower tail" -> zero[Integrate[phi[q], {q, -Infinity, x}, Assumptions -> Element[x, Reals]] - Erfc[-x/Sqrt[2]]/2],
  "log density" -> zero[phi[x] - Exp[-(Log[2 Pi] + x^2)/2]],
  "log sum" -> zero[Exp[h + Log[1 + Exp[l - h]]] - Exp[h] - Exp[l]]
};
Print[checks];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

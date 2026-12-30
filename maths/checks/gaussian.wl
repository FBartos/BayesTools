(* Integrate the original densities one coordinate at a time. All quadratic
   coefficients used below are positive. Keep exact rational data. *)
$MaxExtraPrecision = 100;
zero[x_] := TrueQ[Simplify[x] == 0];
same[x_, y_] := AllTrue[Flatten[{x - y}], zero];
rule = Integrate[Exp[-a t^2/2 + b t + c], {t, -Infinity, Infinity},
                 Assumptions -> {a > 0, Element[{b, c}, Reals]}];
marginal[expr_, v_] := Module[{k = CoefficientList[Expand[expr], v]},
  PowerExpand[Log[rule]] /. {a -> -2 k[[3]], b -> k[[2]], c -> k[[1]]}];
normal[x_, s_] := -Log[2 Pi]/2 - Log[s] - x^2/(2 s^2);
z = {z1, z2};
s = 3/2;
w = {9, 1/4, 1};
o = {1, -2, 1}/3;
y = {2, -1, 3}/2;
design = {{1, -1}, {1, 1}, {1, 2}};
beta = {b1, b2};
members = {{1, 0}, {1/4, 3/4}, {0, 1}};
load = DiagonalMatrix[{2/3, 2/3}];
eta = o + design.beta + s members.load.z;
joint = Total[MapThread[normal, {y - eta, s/Sqrt[w]}]] + Total[normal[#, 1] & /@ z];
integrated = marginal[marginal[joint, z1], z2];

(* A thin orthogonal basis for the weighted predictors. *)
whiten = DiagonalMatrix[Sqrt[w]];
basis = Transpose[Orthogonalize[Transpose[whiten.design]]];
rr = Transpose[basis].whiten.design;
qy = Transpose[basis].whiten.(y - o);
u = whiten.(y - o) - basis.qy;
uz = whiten.members;
cross = Transpose[uz].Transpose[Prepend[Transpose[basis], u]];
mat = IdentityMatrix[2] + Transpose[load].Transpose[uz].uz.load;
lower = Transpose[CholeskyDecomposition[mat]];
rhs = Inverse[lower].Transpose[load].cross;
h0 = rhs[[All, 1]];
hh = rhs[[All, 2 ;;]];
prec = IdentityMatrix[2] - Transpose[hh].hh;
lin = Transpose[hh].h0;
constant = u.u - h0.h0;
gamma = rr.beta - qy;
quad = gamma.prec.gamma + 2 gamma.lin + constant;
logdet = 2 Total[Log[Diagonal[lower]]];
score = -(quad/s^2 + logdet + 3 Log[2 Pi s^2] - Total[Log[w]])/2;
p = Transpose[rr].prec.rr;
h = Transpose[rr].(prec.qy - lin);
base = constant + qy.(prec.qy - 2 lin);

(* Change variables in the conditional draw and check the full density. *)
noise = Transpose[lower].z - (h0 - hh.gamma)/s;
conditional = Total[normal[#, 1] & /@ noise] + Log[Det[lower]];
(* Integrate a slope with nonzero prior mean. Compare with a held slope. *)
open = (integrated /. {b1 -> 1/3, b2 -> -2 t}) + normal[t - 1/4, 1/2];
closed = integrated /. {b1 -> 1/3, b2 -> 0};
held = {1/3, 0}/s;
col = {0, -2}/s;
post = col.p.col + 4;
rate = col.(h/s - p.held) + 1;
mass = (Log[4] - 1/4 + rate^2/post - Log[post])/2;
(* A logit kernel has no working-response normalizer. *)
k = {1, -1, 3}/2;
v = {2, 3, 1}/4;
xx = {1, 1, 1};
zz = {1, 0, -1}/3;
latent = o + xx b1 + zz z1;
direct = marginal[k.latent - (v latent).latent/2 + normal[z1, 1], z1];
den = 1 + (v zz).zz;
d = k - v o;
rss = (v o).o - 2 k.o;
working = -(rss - 2 b1 xx.d + b1^2 (v xx).xx - (zz.d - b1 zz.(v xx))^2/den + Log[den])/2;

(* Hold the second coefficient at zero in the joint prior kernel.
   The variance of the remaining coefficient is conditional, not marginal. *)
gram = {{2, 1}, {1, 2}};
active = {1};
activeCov = Inverse[gram[[active, active]]];
kernel = Exp[-{t, 0}.gram.{t, 0}/2];
variance = Integrate[t^2 kernel, {t, -Infinity, Infinity}] /
           Integrate[kernel, {t, -Infinity, Infinity}];

checks = {
  "weighted QR" -> same[basis.rr, whiten.design],
  "marginal density" -> zero[PowerExpand[integrated - score]],
  "conditional density with Jacobian" -> zero[PowerExpand[joint - integrated - conditional]],
  "coefficient information" -> zero[quad - (beta.p.beta - 2 beta.h + base)],
  "relative gate mass" -> zero[PowerExpand[marginal[open, t] - closed - mass]],
  "conditional coordinate" -> zero[PowerExpand[open - marginal[open, t] - normal[t - rate/post, 1/Sqrt[post]]]],
  "latent kernel" -> zero[PowerExpand[direct - working]],
  "lower covariance factor" -> same[lower.Transpose[lower], mat],
  "inverse transpose solve" -> same[Inverse[Transpose[lower]].Inverse[lower], Inverse[mat]],
  "active precision" -> same[activeCov, {{variance}}]
};
Print[checks];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

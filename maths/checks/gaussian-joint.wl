(* Two correlated rows in one cluster, two nonorthogonal columns. *)
lower = {{2, 0}, {-1, 3/2}};
cov = lower.Transpose[lower];
x = {{1, -2}, {1, 1}};
u = {1, 3/4};
d = DiagonalMatrix[{2, 1/2}];
r = {r1, r2}; z = {z1, z2};
white = Inverse[lower];
load = white.u;
h = 1 + load[[1]]^2;
last = h + load[[2]]^2;
tri = {{1, 0}, {-load[[1]] load[[2]]/h, 1}};
prec = DiagonalMatrix[{1/h, h/last}];
w = Sqrt[prec].tri.white;
base = cov + Outer[Times, u, u];

(* The augmented two-row rotation, before rescaling the innovation. *)
rot = {{Sqrt[q], -a}, {a, Sqrt[q]}}/Sqrt[q + a^2];
before = {Sqrt[q] (e - b/q), y - a e};
after = {Sqrt[q + a^2] (e - (b + a y)/(q + a^2)), Sqrt[q/(q + a^2)] (y - a b/q)};

(* Work in prior units. Compare to the marginal covariance on the data. *)
design = FullSimplify[w.x.d];
scale = DiagonalMatrix[Sqrt[1 + Diagonal[Transpose[design].design]]];
cols = design.Inverse[scale];
gram = Inverse[scale.scale] + Transpose[cols].cols;
upper = FullSimplify[CholeskyDecomposition[gram]];
mode[v_] := Inverse[gram].Transpose[cols].w.v;
pair[v_] := Join[w.v - cols.mode[v], Inverse[scale].mode[v]];
full = base + x.d.d.Transpose[x];
quad[v_] := v.Inverse[full].v;
transport = d.Inverse[scale].Inverse[upper].Inverse[d];
jac = 1/(Det[scale] Det[upper]);

(* The innovation moves with the open slab by its conditional mean. *)
center[beta_] := load.white.(r - x.beta)/(1 + load.load);
beta = {b1, b2}; slab = {s1, s2};
shift[open_] := -load.(white.x.open)/(1 + load.load);
open = transport.slab + beta;
pairing = Append[open, e + shift[open]];
back = Inverse[transport].(Take[pairing, 2] - beta);
checks = {
  "rotation" -> FullSimplify[rot.before == after && Det[rot] == 1, q > 0 && Element[a, Reals]],
  "whitening" -> (w.base.Transpose[w] == IdentityMatrix[2] && Det[w]^2 == 1/Det[base]),
  "gate determinant" -> (Det[w]^2 jac^2 == 1/Det[full]),
  "transport" -> (Det[transport] == jac &&
    transport.d.d.Transpose[transport] == Inverse[Inverse[d.d] + Transpose[x].Inverse[base].x]),
  "translation" -> (Simplify[center[beta] - center[{0, 0}] - shift[beta]] === 0),
  "joint determinant" -> (Det[D[pairing, {Append[slab, e]}]] == jac),
  "reverse map" -> (Simplify[Append[back, Last[pairing] - shift[Take[pairing, 2]]] - Append[slab, e]] === {0, 0, 0}),
  "quadratic" -> (Expand[pair[r].pair[r] - quad[r]] == 0),
  "slope" -> (Expand[quad[r - t z] - quad[r] + 2 t pair[z].pair[r] - t^2 pair[z].pair[z]] == 0)
};
checks = Map[FullSimplify, checks];
Print[checks];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

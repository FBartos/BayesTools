(* Open columns 2 and 3 together. Column 2 shares a Gram block with
   column 1. Column 3 has an independent prior with nonzero mean.
   Compare the determinant and exponent separately in observation space. *)
design = {{1, 0, 1}, {1, 1, 0}, {1, -1, 2}, {1, 2, 1}};
obs = {a, b, c, d};
gram = {{2, 1, 0}, {1, 3, 0}, {0, 0, 1}};
scales = DiagonalMatrix[{2, 2, 3}];
location = {0, 0, m};
evidence[cols_] := Module[{x, v, residual},
  x = design[[All, cols]];
  v = IdentityMatrix[4] + x.scales[[cols, cols]].Inverse[gram[[cols, cols]]].
      scales[[cols, cols]].Transpose[x];
  residual = obs - x.location[[cols]];
  {Det[v], residual.Inverse[v].residual}];
closed = evidence[{1}];
opened = evidence[{1, 2, 3}];

prior = Inverse[scales].gram.Inverse[scales];
post = Transpose[design].design + prior;
score = Transpose[design].obs + prior.location;
block = {2, 3};
schur[h_] := h[[block, block]] -
  Outer[Times, h[[block, 1]], h[[1, block]]]/h[[1, 1]];
w = schur[post];
v = score[[block]] - post[[block, 1]] score[[1]]/post[[1, 1]];
ratio = Det[schur[gram]]/(Det[scales[[block, block]]]^2 Det[w]);
increment = v.Inverse[w].v - (m/3)^2;
(* Start open instead. The swept block is minus this inverse submatrix. *)
inverseBlock = Inverse[post][[block, block]];
mode = LinearSolve[post, score][[block]];

(* Three open standardized columns, one raw and one closed auxiliary.
   The last two coordinates are unchanged at fixed physical effects. *)
coordinates = {x1, x2, x3, raw, inactive};
move = {r x1, r x2, r x3, raw, inactive};
jacobian = Det[D[move, {coordinates}]];
normal[x_] := -(x - location).prior.(x - location)/2;
e = Take[coordinates, 3];
cached[t_] := t m x3/9 - t^2 e.prior.e/2;

(* The roots of the Laplace draw. With x = 1/v = 1/mix inverse Gaussian of mean 1/u
   and shape 2, 2 (x - 1/u)^2 u^2/x = 2 (v - u)^2/v is a squared normal 4 y. *)
root = u + y + Sqrt[y (2 u + y)];
inverseGaussian = Exp[-(mix - u)^2/mix]/Sqrt[Pi mix];
given = Exp[-mix - z^2/(2 mix) + Sqrt[2] z]/Sqrt[Pi mix] /. z -> Sqrt[2] u;

checks = {
  "Laplace law" -> (FullSimplify[given/inverseGaussian, mix > 0 && u > 0] === 1),
  "Laplace roots" -> AllTrue[{root, u^2/root},
    Simplify[2 (# - u)^2/# - 4 y, y > 0 && u > 0] === 0 &],
  "Laplace at zero" -> (Simplify[root /. u -> 0, y > 0] === 2 y),
  "gate determinant" -> (ratio == First[closed]/First[opened]),
  "gate quadratic" -> (Expand[increment - Last[closed] + Last[opened]] === 0),
  "reverse determinant" -> (Det[inverseBlock] Det[w] == 1),
  "reverse quadratic" -> (Expand[mode.Inverse[inverseBlock].mode - v.Inverse[w].v] === 0),
  "rescaling Jacobian" -> (jacobian == r^3),
  "rescaling exponent" -> (Expand[normal[r e] - normal[e] - cached[r] + cached[1]] === 0)};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

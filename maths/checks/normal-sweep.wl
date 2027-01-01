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

checks = {
  "gate determinant" -> (ratio == First[closed]/First[opened]),
  "gate quadratic" -> (Expand[increment - Last[closed] + Last[opened]] === 0),
  "reverse determinant" -> (Det[inverseBlock] Det[w] == 1),
  "reverse quadratic" -> (Expand[mode.Inverse[inverseBlock].mode - v.Inverse[w].v] === 0),
  "rescaling Jacobian" -> (jacobian == r^3),
  "rescaling exponent" -> (Expand[normal[r e] - normal[e] - cached[r] + cached[1]] === 0)};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

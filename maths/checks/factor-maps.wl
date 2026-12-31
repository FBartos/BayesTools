(* A weighted projection is idempotent. Check the removed line as well
   as the residual, so a projected reference cannot pass unnoticed. *)
$HistoryLength = 0;
axis = {-1, 0, 1};
design = Transpose[{ConstantArray[1, 3], axis}];
weights = DiagonalMatrix[{1, 2, 3}];
fit[z_] := LinearSolve[Transpose[design].weights.design, Transpose[design].weights.z];
raw = axis^2;
reference = raw;
line = fit[reference];
residual = reference - design.line;
(* A residual proportional to {3,-3,1} has both weighted moments zero.
   The second difference is unchanged by a line and must be 2. *)
expected = {3, -3, 1}/5;

(* Ordered slopes 0, 2/5, 1, 2 give successive odds 1:4 and 3:5. *)
logits = Log[{1/4, 3/5}];
fractions = 1/(1 + Exp[-logits]);
positions = {1, 2, 3};
shares = Append[fractions, 1] FoldList[Times, 1, 1 - fractions];
increments = 2 shares[[positions]];
checks = {
  "removed training line" -> SameQ[design.line, raw - expected],
  "weighted residual" -> SameQ[residual, expected],
  "ordered increments" -> SameQ[increments, Differences[{0, 2/5, 1, 2}]]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

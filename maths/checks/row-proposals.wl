(* Two proposal corrections in row_updates.h. *)
zero[x_] := TrueQ[FullSimplify[x] === 0];

(* One innovation affects only the first two of three normalized rows.
   Integrate the actual proposal density over the auxiliary shift. *)
w = {2, 1, 3};
k = {1, -2, 3};
v = {1, 2, 0};
eta[z_] := {1, 0, -1} + v z;
pull[z_] := Total[k - w eta[z]];
f[z_] := k . eta[z] - (w eta[z]) . eta[z]/2;
normal[x_, m_, p_] := Sqrt[p/(2 Pi)] Exp[-p (x - m)^2/2];
prec = 1 + v . (w v);
mean[c_] := v . (k - w (eta[0] + c))/prec;
proposal = Integrate[normal[c, pull[x]/Total[w], Total[w]] normal[y, mean[c], prec],
  {c, -Infinity, Infinity}, Assumptions -> Element[{x, y}, Reals]];
reverse = proposal /. {x -> y, y -> x};
delta = pull[y] - pull[x];
change = f[y] - f[x] + delta (2 pull[x] + delta)/(2 Total[w]);
(* The exact likelihood ratio cancels from the two expressions. *)
balance = zero[normal[y, 0, 1] reverse Exp[change] - normal[x, 0, 1] proposal];

(* Independent reference for the level refresh. The remaining contrast
   is a univariate marginal of a correlated Gaussian, with known variance.
   Cancel the refreshed standard normal against the same prior coordinate. *)
lower = {{2, 0}, {-1, 3}};
m = {1, -2};
level = {3, 4}/5;
contrast = {-4, 3}/5;
z = {x, y};
variance = contrast . Inverse[lower . Transpose[lower]] . contrast;
reference = (contrast . (z - m))^2/(2 variance) - (contrast . z)^2/2 + Log[variance]/2;
e = Transpose[lower] . (z - m);
turned = Transpose[lower] . level;
curvature = turned . turned;
slope = turned . e;
answer = (e . e - z . z)/2 - Log[Det[lower]];
adjusted = answer + ((level . z)^2 + Log[curvature] - slope^2/curvature)/2;
projection = zero[adjusted - reference];

Print["Auxiliary shift and reverse proposal: ", balance];
Print["Projected gate proposal: ", projection];
Exit[If[balance && projection, 0, 1]]

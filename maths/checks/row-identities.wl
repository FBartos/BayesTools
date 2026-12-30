(* Identities in latent_rows.h, polya_gamma.h, log_gamma_mixture.h and group_quadrature.h. *)
zero[x_] := TrueQ[FullSimplify[x] === 0];

(* A Student observation after integrating the relative precision. *)
prior = (a/2)^(a/2) w^(a/2 - 1) Exp[-a w/2]/Gamma[a/2];
normal = Sqrt[w/(2 Pi)] Exp[-w z^2/2]/s;
marginal = Integrate[prior normal, {w, 0, Infinity},
  Assumptions -> {a > 0, s > 0, z > 0}];
student = Gamma[(a + 1)/2] (1 + z^2/a)^(-(a + 1)/2)/(s Sqrt[a Pi] Gamma[a/2]);

(* A shifted negative binomial logit with a Polya-Gamma weight. *)
shifted = (y - a) (x - h)/2 - w (x - h)^2/2;
linear = (y - a)/2 + w h;

(* Arrival time T with rate lambda, e = -log(T) - log(lambda). *)
time = Exp[-u]/lambda;
arrival = lambda^3 time^2 Exp[-lambda time] (-D[time, u])/Gamma[3];
error = Exp[-3 u - Exp[-u]]/Gamma[3];

(* The reduction stores minus twice the log factor, including the offset o. *)
k = l - w o;
packed = w v^2 - 2 k v - (l + k) o;

(* Adaptive rule with a non-diagonal lower Cholesky factor. Evaluate the
   normal integral directly and by the reweighted standard normal rule.
   For this quadratic the reweighted integrand must be constant. *)
lower = {{2, 0}, {-1, 3}};
center = {1, -2};
height[p_] := -(p - center) . lower . Transpose[lower] . (p - center)/2;
direct = Integrate[Exp[height[{r, t}]]/(2 Pi), {r, -Infinity, Infinity}, {t, -Infinity, Infinity}];
node = center + Inverse[Transpose[lower]] . {r, t};
rule = Exp[Expand[height[node] + (r^2 + t^2)/2]]/(Times @@ Diagonal[lower]);

checks = {
  "Student scale and constant" -> TrueQ[FullSimplify[marginal == student, {a > 0, s > 0, z > 0}]],
  "logit shift" -> zero[shifted - (shifted /. x -> 0) - (linear x - w x^2/2)],
  "arrival Jacobian" -> zero[arrival - error],
  "offset" -> zero[packed - (w (v + o)^2 - 2 l (v + o))],
  "quadrature Jacobian and tilt" -> zero[direct - rule]};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

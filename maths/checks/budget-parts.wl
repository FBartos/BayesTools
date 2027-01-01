(* Two units, the first split. Differentiate the inverse map directly.
   Columns of the derivative are with respect to the three log amounts.
   The joint prior uses shapes a=3, b=2, alpha=(2,4), c=3, d=1. *)
check[v_, u_] := Module[{r, p, lambda, jac, density, parts},
  r = u/(1 + u);
  p = v/(v + z);
  lambda = f/(f + h);
  (* The inverse map reverses orientation in this order. *)
  jac = -Det[D[{r, p, lambda}, {{f, h, z}}].DiagonalMatrix[{f, h, z}]];
  density = r^2 (1 - r) p (1 - p)^3 lambda^2 jac;
  parts = u^3/(1 + u)^5 v^2 z^4/(v + z)^6 f^3 h/(f + h)^4;
  Together[density - parts] === 0
];

(* z is the second unit. Omitting the open total when none is open
   recovers the same transformation as keeping both shares. *)
results = {
  "kept shares or all closed" -> check[f + h, f + h + z],
  "both halves open" -> check[f + h, f + h],
  "fixed only" -> check[f, f + z],
  "random only" -> check[h, h],
  "split unit closed" -> check[f + h, z]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]

(* .converted_parts: k = 2, p = 5, eta = 1. Start with independent vine
   coordinates, whose density exponents are 3/2 and 1. *)
assumptions = -1 < x < 1 && -1 < y < 1;
projection = {x, y Sqrt[1 - x^2]};
jacobian = Det[D[projection, {{x, y}}]];
vine = (1 - x^2)^(3/2) (1 - y^2)/(Beta[1/2, 5/2] Beta[1/2, 2]);
(* For squared radius u the polar area element is du d(angle)/2. *)
ball[u_] := 2 (1 - u)/Pi;
shape = 1 + (5 - 2 - 1)/2;
checks = {
  "projected density" -> TrueQ[FullSimplify[
    vine/jacobian == ball[projection . projection], assumptions]],
  "squared radius" -> TrueQ[FullSimplify[
    Pi ball[u] == (1 - u)^(shape - 1)/Beta[1, shape], 0 < u < 1]]
};
Scan[Print[#] &, checks];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

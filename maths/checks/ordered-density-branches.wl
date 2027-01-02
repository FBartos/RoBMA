(* For U ~ Beta(3,1), check the fixed-total Jacobian against the CDF. *)
check[name_, value_] := If[TrueQ[value], Print["PASS ", name],
  Print["FAIL ", name, "  ", value]; Exit[1]];
shareDensity[u_] := 3 u^2;
scale = (1/2) 4;
check["fixed total", Simplify[
  D[Integrate[shareDensity[u], {u, 0, y/2}], y] == shareDensity[y/scale]/scale]];

(* W = 2T + R, with R - T/2 fixed. At W = 0 the observation still
   depends on U through U(T + R). Take y = 0 and SD = 1/2. *)
line = First[Solve[{2 t + r == 0, r - t/2 == 5/4}, {t, r}]];
likelihood[u_] := Exp[-2 (u (t + r))^2] /. line;
(* After removing the common density of W at zero, the numerator for
   U W is E[L(U)/U]. Its shifted Beta(2,1) form must retain L(U). *)
physical = Integrate[shareDensity[u] likelihood[u]/u, {u, 0, 1}];
shifted = (3/2) Integrate[2 u likelihood[u], {u, 0, 1}];
check["varying likelihood at zero", FullSimplify[physical == shifted]];
Exit[0];

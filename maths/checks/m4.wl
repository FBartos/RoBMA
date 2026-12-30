(* Two estimates with a shared sampling error. Compare the joint
   normal conditional with the scalar solve and innovation factors. *)
g = {g1, g2};
d = {d1, d2};
l = {l1, l2};
r = {r1, r2};
latent = DiagonalMatrix[g];
noise = DiagonalMatrix[d] + Outer[Times, l, l];
gain = latent . Inverse[latent + noise];
post = latent - gain . latent;
m = d + g;
q = 1 + (l/m) . l;
center = (l/m) . r/q;
k = g/m;
shift = k (r - l center);
cov = DiagonalMatrix[k d] + Outer[Times, k l, k l]/q;
complement = IdentityMatrix[2] - gain;
innovation = complement . latent . Transpose[complement] + gain . noise . Transpose[gain];

(* Normalizing the powered sampling law at a fixed residual.
   The first two moments are with respect to the latent deviation. *)
kernel = Exp[-x^2/(2 h) - w (y - x)^2/(2 v)]/(Sqrt[2 Pi h] (2 Pi v)^(w/2));
moments = Integrate[{1, x, x^2} kernel, {x, -Infinity, Infinity},
  Assumptions -> h > 0 && v > 0 && w > 0 && Element[y, Reals]];
a = h/(h + v/w);
zero[expr_] := And @@ (TrueQ[Cancel[Together[#]] === 0] & /@ Flatten[{expr}]);
checks = {
  zero[gain . r - shift],
  zero[post - cov],
  zero[post - innovation],
  zero[moments[[2]]/moments[[1]] - a y],
  zero[moments[[3]]/moments[[1]] - (a y)^2 - a v/w]
};
Print[checks];
Exit[If[TrueQ[And @@ checks], 0, 1]];

(* Two correlated measurements with a common random intercept.
   The compiled equation is exercised in test-maths-sampling-graph-gates.R. *)
ClearAll["Global`*"];
sampling = {{4, 2}, {2, 2}};
kernel = {{1, 1}, {1, 1}};
dense = sampling + tau^2 c kernel;

(* Cholesky whitening maps the common loading to (1/2,1/2).
   Rotate it onto the first axis. *)
rotate = {{1, 1}, {1, -1}} . Inverse[{{2, 0}, {1, 1}}]/Sqrt[2];
genEig = {1/2, 0};
genScale = tau^2 c;
white[scale_] := DiagonalMatrix[1 + genEig scale];
zero[x_] := AllTrue[Flatten[{x}], Together[#] === 0 &];
checks = {
  "whitened covariance" -> zero[rotate . dense . Transpose[rotate] - white[genScale]],
  "precision on original scale" ->
    zero[Transpose[rotate] . Inverse[white[genScale]] . rotate - Inverse[dense]],
  "squared density normalizer" ->
    zero[Det[rotate]^2/Det[white[genScale]] - 1/Det[dense]],
  "reject doubled variance coefficient" ->
    !zero[rotate . dense . Transpose[rotate] - white[2 genScale]]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]

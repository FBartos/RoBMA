(* Exact comparisons for mv_postfit.cpp and selection_jags.cpp.
   Run from the package root with math -script maths/checks/native-gaussian.wl. *)
zero[x_] := AllTrue[Flatten[{x}], Together[#] === 0 &];

(* Rank-one update in diagonal coordinates for a general loading vector. *)
diag = DiagonalMatrix[{d1, d2, d3}];
u = {1, -2, 1};
r = {x, y, z};
rot = diag + b Outer[Times, u, u];
den = 1 + b u . Inverse[diag] . u;
coef = (u . Inverse[diag] . r)/den;
gap = r - b coef u;
quad = b coef^2 + gap . Inverse[diag] . gap;

(* Two tips descend from one parent. Rows 1 and 2 share a study,
   rows 1 and 3 share a tip. The group covariance includes a tip nugget. *)
v = DiagonalMatrix[{1/3, 1/5, 1/4}];
study = {1, 1, 0};
tips = {{1, 0}, {0, 1}, {1, 0}};
steps = DiagonalMatrix[{2/5, 3/7, 1/6, 1}];
diff = {{1, 0, -1, 0}, {0, 1, -1, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
prior = Transpose[diff] . Inverse[steps] . diff;
design = Transpose[Join[Transpose[tips], {{0, 0, 0}, study/2}]];
post = prior + Transpose[design] . Inverse[v] . design;
rhs = Transpose[design] . Inverse[v] . r;
group = {{2/5, 0}, {0, 3/7}} + 1/6;
base = v + Outer[Times, study, study]/4;
cov = base + tips . group . Transpose[tips];
prec = Inverse[cov];
schur = Inverse[group] + Transpose[tips] . Inverse[base] . tips;
q = Transpose[tips] . Inverse[base] . r;

(* Delete the first outcome. For latent prediction retain all outcomes. *)
reg = cov[[1, 2 ;;]] . Inverse[cov[[2 ;;, 2 ;;]]];
random = cov - v;
gain = random . prec;
comp = IdentityMatrix[3] - gain;

(* The conditioned grid route factors the joint density of latent mean and z.
   Compare the squared scale products and twice the negative log kernels. *)
tot = s^2 + t^2;
center = c + s^2 (z - c)/tot;
eff = s^2 t^2/tot;
phi[x_] := Exp[-x^2/2]/Sqrt[2 Pi];
cdf[x_] := (1 + Erf[x/Sqrt[2]])/2;
results = {
  "rotation determinant" -> zero[Det[rot] - Det[diag] den],
  "rotation quadratic" -> zero[r . Inverse[rot] . r - quad],
  "tree determinant" -> zero[Det[cov] - Det[v] Det[steps] Det[post]],
  "tree quadratic" -> zero[r . prec . r - (r . Inverse[v] . r - rhs . Inverse[post] . rhs)],
  "group determinant" -> zero[Det[cov] - Det[base] Det[group] Det[schur]],
  "group quadratic" -> zero[r . prec . r - (r . Inverse[base] . r - q . Inverse[schur] . q)],
  "deletion mean" -> zero[reg . Rest[r] - (x - (prec . r)[[1]]/prec[[1, 1]])],
  "deletion variance" -> zero[cov[[1, 1]] - reg . cov[[2 ;;, 1]] - 1/prec[[1, 1]]],
  "latent variance" -> zero[gain . v . Transpose[gain] + comp . random . Transpose[comp] -
    (random - gain . random)],
  "grid scales" -> zero[tot eff - s^2 t^2],
  "grid exponent" -> zero[(m - c)^2/s^2 + (z - m)^2/t^2 - (z - c)^2/tot - (m - center)^2/eff],
  "first moment primitive" -> zero[D[-phi[x], x] - x phi[x]],
  "second moment primitive" -> zero[D[cdf[x] - x phi[x], x] - x^2 phi[x]],
  "missing branch determinant detected" -> !zero[Det[cov] - Det[v] Det[post]]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]

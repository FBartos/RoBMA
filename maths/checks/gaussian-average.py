"""Check the row transformations independently with exact SymPy matrices."""
from sympy import Matrix, Rational, diag, eye, simplify, symbols

U = Matrix([[3, -4], [4, 3]])/5
D = diag(1, 17)
V = U*D*U.T
X = Matrix([[1, 1999, 2], [1, 2004, -1]])
b = symbols("b", nonnegative=True)
L = V.cholesky()
for name, shift, T, P, wrong in [
    ("whitening", 0, L.inv(), eye(2), L.T.inv()),
    ("rotation", b, U.T, (D+b*eye(2)).inv(), U)
]:
    K = V + shift*eye(2)
    if simplify(T.T*P*T - K.inv()) != Matrix.zeros(2):
        raise ArithmeticError(name)
    if simplify(P.det()*T.det()**2 - 1/K.det()) != 0:
        raise ArithmeticError("Jacobian")
    if simplify(X.T*(wrong.T*P*wrong-K.inv())*X) == Matrix.zeros(3):
        raise ArithmeticError("reversed transformation escaped detection")
    print("ok", name)

# Compare direct and rotated covariance for every pair of variance switches.
r = Rational(1, 3)
Z = Matrix.ones(2, 1)
for first in (0, 1):
    for second in (0, 1):
        active = first*r*Z*Z.T
        residual = second*(1-r)*eye(2)
        direct = U.T*(V+active+residual)*U
        mapped = D + U.T*active*U + residual
        if direct != mapped or (first and direct == D+active+residual):
            raise ArithmeticError("split components")
print("ok four masks")

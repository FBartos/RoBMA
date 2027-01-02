"""Check the gate design with crossed intercepts and a held offset."""
from sympy import Matrix, diag, eye, symbols

a, b = symbols("a b", positive=True)
# Stacked by term, with group sizes 2 and 3.
members = [[1, 1, 2, 2], [1, 2, 3, 1]]
Z = Matrix([[a, 0, b, 0, 0], [a, 0, 0, b, 0], [0, a, 0, 0, b], [0, a, b, 0, 0]])
z = Matrix([1, 2, -1, 3, 5])
offset = Matrix([-1, 2, 3, -4])
X = Matrix([[1, 0], [1, 1], [1, -2], [1, 4]])
P = diag(2, 3, 4, 5)
H = (eye(5) + Z.T*P*Z).subs({a: 2, b: 3}).inv()*(Z.T*P*X).subs({a: 2, b: 3})
start, end = Matrix([1, 0]), Matrix([0, -1])
zp = z + H*(start-end)
W = X-Z*H
pred = offset + X*start + Z*z + W*(end-start)
direct = Matrix([offset[i] + X.row(i).dot(end) + a*zp[members[0][i]-1] +
                 b*zp[2+members[1][i]-1] for i in range(4)])
if (pred-direct).expand() != Matrix.zeros(4, 1):
    raise ArithmeticError("group offsets")
if (pred-direct+Z*H*(end-start)).expand() == Matrix.zeros(4, 1):
    raise ArithmeticError("omitted shift escaped detection")
print("ok crossed groups and held term")

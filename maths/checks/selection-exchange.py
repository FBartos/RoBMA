"""Independent identities for the dense product-selection proposal and correction."""
from itertools import product
from sympy import Matrix, Rational, diff, exp, factor, pi, simplify, sqrt, symbols


def check(identity, mistake):
    if simplify(identity) != 0 or simplify(mistake) == 0:
        raise ArithmeticError((identity, mistake))


# Weighted tail integrals at one jump. Both antiderivatives vanish at infinity.
t, rate, h = symbols("t rate h", positive=True)
phi = exp(-t**2 / 2) / sqrt(2 * pi)
check(diff(-phi, t) - t * phi, diff(phi, t) - t * phi)
check(diff(-t * phi, t) - (t**2 - 1) * phi, diff(-phi, t) - (t**2 - 1) * phi)
a, b, mass, d, u, v, cov = symbols("a b M d u v C", positive=True)
# Regress two remaining coordinates on the standardized row, then center.
raw = cov - u*v/d**2 + u*v/d**2 * (1 + b/mass)
central = raw - (u*a/(mass*d)) * (v*a/(mass*d))
shift = a/(mass*d)
change = b/(mass*d**2) - shift**2
check(central - cov - u*v*change, central - cov - u*v*b/(mass*d**2))

# The truncated normal proposal leaves a constant log density ratio.
log_ratio = -rate*(t-h) - (t-rate)**2/2 + t**2/2
check(diff(log_ratio, t), diff(log_ratio + (t-rate)**2, t))

# Compare extended densities for three residuals at every possible index.
# Each slot is a complete residual vector. Distinct masses stand for H(z).
B0, B1, T0, T1, Z0, Z1 = symbols("B0 B1 T0 T1 Z0 Z1", positive=True)
x = Matrix(symbols("x:3", positive=True))
y = Matrix(symbols("y:3", positive=True))
r = [a/b for a, b in zip(x, y)]
C = B1*T0/(B0*T1)
for i in range(3):
    left = B0/Z0 * T1 * y[0]*y[1]*y[2]/Z1**3 * r[i]/sum(r)
    right = B1/Z1 * T0 * x[i]/Z0 * y[(i+1)%3]*y[(i+2)%3]/Z1**2 / 3
    ratio = factor(right/left)
    check(ratio - C*sum(r)/3, ratio - C)
    check(1/ratio - 3/(C*sum(r)), 1/ratio - sum(1/q for q in r)/(3*C))

# Finite two-point example with capped rejection. Enumerate successful paths
# and add the integrated fallback, testing flow across two blocks
# of the same proposal (different conditional laws, one direction coin).


def paths(block, i, reverse, discard):
    masses, success = block
    other = 1-i
    masses = [list(map(Rational, row)) for row in masses]
    p = [[q/sum(row) for q in row] for row in masses]
    # At most two rejection attempts per draw.
    cap = [a + (1-a)*a for a in success]
    origins = [other, i if reverse else other]
    ok = cap[origins[0]] * cap[origins[1]] * (cap[i] if discard else 1)
    yield 1-ok, sum(masses[i])/sum(masses[other])
    for j,k in product(range(2), repeat=2):
        prob = ok * p[origins[0]][j] * p[origins[1]][k]
        values = [masses[i][z]/masses[other][z] for z in [j,k]]
        yield prob, 2/sum(1/q for q in values) if reverse else sum(values)/2


blocks = [
    ([[1, 4], [3, 2]], [Rational(1, 4), Rational(3, 5)]),
    ([[3, 2], [1, 6]], [Rational(2, 5), Rational(2, 3)]),
]


def flow(i, discard):
    score = [Rational(1, 5*5), Rational(2, 5*7)]
    moves = [(False, False), (True, True)]
    total = 0
    for directions in moves:
        laws = [paths(b, i, rev, discard) for b, rev in zip(blocks, directions)]
        for (p0, r0), (p1, r1) in product(*laws):
            ratio = Rational(2)**(1-2*i) * r0*r1
            total += p0*p1*min(1, ratio)
    return score[i]*total/len(moves)


check(flow(0, True) - flow(1, True), flow(0, False) - flow(1, False))
print("Projection, envelope, both exchange ratios and capped two-block flows passed.")

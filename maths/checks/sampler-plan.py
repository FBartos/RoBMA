"""Check the location transport and the allocation used in sampler declarations."""
import sympy as s


def check(identity, wrong):
    if s.simplify(identity) != 0 or s.simplify(wrong) == 0:
        raise AssertionError((identity, wrong))


# Complete one working square with a nonzero offset and a nonzero prior mean.
b, y, x, m, o = s.symbols("b y x m o", real=True)
p, d = s.symbols("p d", positive=True)
h = 1/d + p*x**2
u = (m/d + x*p*(y-o))/h
objective = (b-m)**2/d + p*(y-o-x*b)**2
residual = objective - objective.subs(b, u) - h*(b-u)**2
check(residual, objective - objective.subs(b, u) - h*(b-u.subs(o, 0))**2)
transport = u + (b-m)/s.sqrt(h*d)
check(s.diff(transport, b) - 1/s.sqrt(h*d), s.diff(transport, b) - 1)

# A retained study effect supplies the off-diagonal covariance only within study.
tau, rho, se = s.symbols("tau rho se", positive=True)
z, e1, e2 = s.symbols("z e1 e2")
rows = s.Matrix([tau*s.sqrt(rho)*z + tau*s.sqrt(1-rho)*e for e in (e1, e2)])
loadings = rows.jacobian([z, e1, e2])
cov = loadings * loadings.T + se**2*s.eye(2)
check(cov[0, 0] - se**2 - tau**2, cov[0, 0] - se**2 - rho*tau**2)
check(cov[0, 1] - rho*tau**2, cov[0, 1] - (1-rho)*tau**2)
print("Location transport and variance allocation identities passed, including negative controls.")

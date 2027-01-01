"""Identities of R/total-budget.R. Needs sympy and mpmath: python maths/checks/total-budget.py"""
import mpmath as mp
import sympy as sp

T, r, U, tau = sp.symbols("T r U tau", positive=True)
results = {}

# (U, tau) = (T^2 r, T sqrt(1 - r)) and its Jacobian
jacobian = sp.Matrix([T**2 * r, T * sp.sqrt(1 - r)]).jacobian([T, r]).det()
results["total and share"] = sp.simplify(sp.Abs(jacobian) - T**2 / sp.sqrt(1 - r)) == 0 or \
    sp.simplify(jacobian**2 - T**4 / (1 - r)) == 0
inverse = {r: U / (U + tau**2), T: sp.sqrt(U + tau**2)}
results["factor tau / T^3"] = sp.simplify((sp.sqrt(1 - r) / T**2).subs(inverse) - tau / sp.sqrt(U + tau**2)**3) == 0

# (U, phi) -> V = U phi has the Jacobian U^(k - 1), here for three terms
a, b = sp.symbols("a b", positive=True)
parts = sp.Matrix([U * a, U * b, U * (1 - a - b)]).jacobian([U, a, b]).det()
results["division"] = sp.simplify(sp.Abs(parts) - U**2) == 0 or sp.simplify(parts**2 - U**4) == 0

# The density over two coefficients and the residual SD integrates to the
# probability of a region, T ~ Exponential(1), R ~ Beta(2, 3), phi ~ Dirichlet(1, 2),
# with a term of one column and one of two columns in units of its radius.
alpha = (1, 2)


def density(x, radius, s):
    v = (x**2, radius**2)
    u = v[0] + v[1]
    t = mp.sqrt(u + s**2)
    share = u / t**2
    prior = mp.exp(-t) * 12 * share * (1 - share)**2 * s / t**3
    division = mp.gamma(3) / (mp.gamma(1) * mp.gamma(2)) * u**(1 - 3) * v[0]**(alpha[0] - 1) * v[1]**(alpha[1] - 1)
    direction = mp.gamma(mp.mpf(1) / 2) / mp.sqrt(mp.pi) * v[0]**(mp.mpf(1) / 2) * mp.gamma(1) / mp.pi
    return prior * division * direction * 2 * mp.pi * radius


# Spherical coordinates (x, radius, s) = t (sin a cos b, sin a sin b, cos a)
def integrand(t, a, b):
    return density(t * mp.sin(a) * mp.cos(b), t * mp.sin(a) * mp.sin(b), t * mp.cos(a)) * t**2 * mp.sin(a)


mp.mp.dps = 15
at = mp.mpf("1.3")
angles = 2 * mp.quad(lambda a, b: integrand(at, a, b), [0, mp.pi / 2], [0, mp.pi / 2])
results["density of the total"] = abs(angles - mp.exp(-at)) < 1e-8

# The share of the open terms is a product of independent beta variables
value = mp.mpf("0.3")
product = mp.quad(lambda x: 12 * (value / x) * (1 - value / x)**2 / x * x**mp.mpf("0.5") * (1 - x)**mp.mpf("1.5") / mp.beta(1.5, 2.5), [value, 1])
below = lambda y: mp.quad(lambda x: (1 if y >= x else mp.betainc(2, 3, 0, y / x, regularized=True)) *
                          x**mp.mpf("0.5") * (1 - x)**mp.mpf("1.5") / mp.beta(1.5, 2.5), [0, y, 1])
results["share of open terms"] = abs(mp.diff(below, value, h=mp.mpf("1e-4")) - product) < 1e-5

# Removed shares: (T, R) -> (T sqrt(1 - R (1 - x)), R x / (1 - R + R x)) given the part x of the open terms
t, x, rho = sp.symbols("t x rho", positive=True)
k = 1 - r + r / x
T_declared, R_declared = t * sp.sqrt(k), r / (x * k)
results["realized total"] = sp.simplify(T_declared**2 * (1 - R_declared * (1 - x)) - t**2) == 0
results["realized share"] = sp.simplify(R_declared * x / (1 - R_declared + R_declared * x) - r) == 0
change = sp.Matrix([T_declared, R_declared]).jacobian([t, r]).det()
results["removed shares"] = sp.simplify(change - 1 / (x * k**sp.Rational(3, 2))) == 0

for name, holds in results.items():
    print(name, bool(holds))
raise SystemExit(0 if all(bool(x) for x in results.values()) else 1)

"""Exact checks for the gate proposal and its reverse. Run with SymPy."""
from sympy import Matrix, Rational, diag, diff, erf, exp, log, pi, simplify, sqrt, symbols


def check(name, reference, value, wrong):
    if simplify(value-reference) != 0 or simplify(wrong-reference) == 0:
        raise ArithmeticError(name)
    print("ok", name)


# A negative-direction row. Differentiate its density directly.
mu, cut, y = symbols("mu cut y", real=True)
p, w = symbols("p w", positive=True)
t = (-mu-cut)*sqrt(p)
mass = w + (1-w)*(1+erf(t/sqrt(2)))/2
d = (1-w)*exp(-t*t/2)/sqrt(2*pi)
ell = -p*(y-mu)**2/2-log(mass)
slope = -sqrt(p)*d/mass
check("score", diff(ell, mu), p*(y-mu)-slope, p*(y-mu)+slope)
info = p*(1-t*d/mass)-slope**2
check("information", -diff(ell, mu, 2), info, info+slope**2)

# A shear in the second coordinate, with the first raw coefficient dormant.
b, c, z, h, k, bp, cp = symbols("b c z h k bp cp", real=True)
u = z+k*c
jac = Matrix([b, c, u]).jacobian([b, c, z])
check("Jacobian", 1, jac.det(), 2*jac.det())
zp = u-h*bp
check("reverse shift", z, zp+h*bp-k*c, zp+h*bp+k*c)

# Scores in two different masks. Raw priors count dormant values as well.
H = Matrix([[h, k]])
D = diag(3, 5)
Z = H.T*H
g = H.T*u
Q = Matrix([[5, 1], [1, 7]]) + Z
r = Matrix([2, -3]) + g
old, new = Matrix([0, c]), Matrix([bp, 0])


def proposal(raw, active):
    return -raw.dot(D*raw)/2+r.dot(active)-active.dot(Q*active)/2


def correction(x):
    return (r-g).dot(x)-x.dot((Q-Z)*x)/2


prior_change = (3*(b**2-bp**2)+5*(c**2-cp**2)+z**2-zp**2)/2
reverse = proposal(Matrix([b, c]), old)-proposal(Matrix([bp, cp]), new)
check("reverse proposal", prior_change+reverse, correction(old)-correction(new), prior_change-reverse)

# All active, verifying that the cross product has coefficient one.
x = Matrix([bp, cp])
half = 2*bp-3*cp-(5*bp**2+7*cp**2)/2
check("off diagonal", correction(x), half-bp*cp, half-2*bp*cp)
L = (D+Q-Z).cholesky()
v = L.inv()*(r-g)
check("mask integral", (r-g).dot((D+Q-Z).inv()*(r-g)), v.dot(v), v.dot(v)/2)
check("mask normalization", D.det()/(D+Q-Z).det(), D.det()/L.det()**2, 1/L.det()**2)

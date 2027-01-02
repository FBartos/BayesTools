"""Run with Python and SymPy. Compare marginal and conditional calculations."""
from sympy import Matrix, Rational, diag, exp, eye, integrate, oo, pi, simplify, sqrt, symbols


def check(name, reference, value, wrong):
    if simplify(value - reference) != 0 or simplify(wrong - reference) == 0:
        raise ArithmeticError(name)
    print("ok", name)


# A normal mixture over chi-squared precision, normalized on the positive half-line.
a, u, s = symbols("a u s", positive=True)
density = sqrt(2*a*u/pi)*exp(-a*u*s**2/2)*exp(-u/2)/sqrt(2*pi*u)
marginal = integrate(density, (u, 0, oo))
check("positive slope", 2*sqrt(a)/(pi*(1+a*s**2)), marginal, marginal/2)

# Observation-space covariance after normal regression vs. the two triangular solves.
X = Matrix([[1, 2], [1, -3], [1, 1]])
W, D = diag(3, 5, 2), diag(4, 7)
z, y = Matrix([3, 4, 2]), Matrix([1, 2, -3])
C = W.inv() + X*D.inv()*X.T
L = (D + X.T*W*X).cholesky()
h, v = (L.inv()*X.T*W*x for x in (y, z))
b, g = (L.T.inv()*x for x in (v, h))
check("mass determinant", C.det(), L.det()**2/(D.det()*W.det()), L.det()**2/W.det())
check("mass quadratic", y.dot(C.inv()*y), y.dot(W*y)-h.dot(h), y.dot(W*y)+h.dot(h))
for name, x, r in [("information", z, b), ("score", y, g)]:
    residual = (z-X*b).dot(W*(x-X*r))
    check(name, z.dot(C.inv()*x), residual+b.dot(D*r), residual)

# Equicorrelation and sequential elimination.
L = Matrix([[1, 0, 0], [Rational(1, 2), sqrt(3)/2, 0],
            [Rational(1, 2), 1/sqrt(12), sqrt(Rational(2, 3))]])
check("loading", 0, (L*L.T - (eye(3)+Matrix.ones(3))/2).norm(), (L.T*L-eye(3)).norm())
A = Matrix([[1, 0], [2, 1], [1, 3]])
P = W
for col in (A[:, 0], A[:, 1]):
    P = P - P*col*col.T*P/(1+col.dot(P*col))
check("two innovations", 0, (P-(W.inv()+A*A.T).inv()).norm(), (W-P).norm())

# Split gate proposal preserves effective SD. The reverse uniforms cancel.
t, r, rp = symbols("t r rp", positive=True)
tp = t/sqrt(1-rp)
jac = Matrix([tp, r, rp]).jacobian([t, rp, r]).det()
check("on to off Jacobian magnitude", tp/t, -jac, 1)
z0, mu = symbols("z0 mu", real=True)
prior = exp(-z0**2/2)
proposal = sqrt(a)*exp(-a*(z0-mu)**2/2)
ratio = exp((a*(z0-mu)**2-z0**2)/2)/sqrt(a)
check("reverse innovation density", prior/proposal, ratio, 1/ratio)

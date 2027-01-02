"""Check proposal maps, Jacobians and endpoint corrections for grouped samplers."""
from sympy import Matrix, diag, diff, eye, simplify, sqrt, symbols, zeros


def check(identity, mistake):
    if simplify(identity) != 0 or simplify(mistake) == 0:
        raise ArithmeticError((identity, mistake))


# Orthonormal simplex coordinates and their lift.
H = zeros(3, 4)
for k in range(1, 4):
    for j in range(k + 1):
        H[k - 1, j] = (1 if j < k else -k) / sqrt(k * (k + 1))
if H * H.T != eye(3) or H * Matrix.ones(4, 1) != zeros(3, 1):
    raise ArithmeticError("Helmert map")

# Rank-one whitening in rotated coordinates, r^2 = 1 + b*v'v.
r, b = symbols("r b", positive=True)
alpha = b / (r * (1 + r))
gamma = (r**2 - 1)/b
check((1 - alpha*gamma)**2 * r**2 - 1, (1 + alpha*gamma)**2 * r**2 - 1)

# Invert the transported slab from a general triangular precision factor.
# Moving a cluster by a linear function of that slab leaves the determinant.
s, t, d, e, l, n = symbols("s t d e l n", positive=True)
m, x, y, z, k, j = symbols("m x y z k j")
L = Matrix([[l, 0], [m, n]])
S, D = diag(s, t), diag(d, e)
closed = Matrix([x, y])
mode = Matrix([k, j])
opened = D * (mode + L.T.inv() * S.inv() * closed)
back = S * L.T * (D.inv() * opened - mode)
if simplify(back - closed) != zeros(2, 1):
    raise ArithmeticError("inverse transport")
moved = Matrix([*opened, z + k*opened[0] + j*opened[1]])
det = moved.jacobian([x, y, z]).det()
check(det - d*e/(s*t*l*n), det - d*e*l*n/(s*t))
# Conditional draw in the common coordinates must weight the open cell by det.
f0, f1 = symbols("f0 f1", positive=True)
p = f1*det/(f0 + f1*det)
check(f0*p - f1*det*(1-p), f0*p - f1*(1-p))

# Intercept translation for two independent innovations.
mu, m0, u = symbols("mu m0 u")
prec, load = symbols("prec load", positive=True)
q = prec*(mu + u - m0)**2 + (x-u/load)**2 + (y-u/load)**2
P = prec + 2/load**2
mean = (prec*(m0-mu) + (x+y)/load)/P
check(diff(q - P*(u-mean)**2, u), diff(q - P*(u+mean)**2, u))

# Differentiate both scale maps with two innovations in the original coordinates.
a, w, c = symbols("a w c", positive=True)
simple = Matrix([a*c, x/c, y/c])
jac = simple.jacobian([a, x, y]).det()
check(jac - 1/c, jac - c)
v = 1-w+w*c**2
split = Matrix([a*sqrt(v), w*c**2/v, x/c, y/c])
jac = split.jacobian([a, w, x, y]).det()
check(jac - 1/(v*sqrt(v)), jac - 1/sqrt(v))
check(split[0]**2 * (1-split[1]) - a**2*(1-w), split[0]**2*(1-w) - a**2*(1-w))

# Compare forward and reverse extended flows. A sweep is surrogate reversible,
# whereas a separate prior-reversible step needs the likelihood change back.
p0, p1, l0, l1, t0, t1, f, g = symbols("p0 p1 l0 l1 t0 t1 f g", positive=True)
correction = l1*t0*g/(l0*t1*f)
sweep = (p1*l1*g)/(p0*l0*f) * (p0*t0)/(p1*t1)
extra = (p1*l1*g)/(p0*l0*f) * p0/p1
check(sweep - correction, sweep - 1/correction)
check(extra - correction*t1/t0, extra - correction)
print("Tangent, whitening, gate, shift, scale and correction identities passed.")

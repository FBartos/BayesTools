"""Verify the measures used by the joint random effect updates."""
import sympy as s


def check(target, value, wrong):
    if s.simplify(target-value) != 0 or s.simplify(target-wrong) == 0:
        raise AssertionError((target, value, wrong))


# A nested split. The first share is subsequently split into two.
a, b, c = s.symbols("a b c", positive=True)
total = a+b+c
tree = s.Matrix([s.sqrt(total), (a+b)/total, a/(a+b)])
jacobian = 1/(2*s.sqrt(total)*total*(a+b))
check(abs(tree.jacobian([a, b, c]).det()), jacobian, jacobian*(a+b))
x, y, d, z = s.symbols("x y d z", real=True)
chart = s.Matrix([s.log(s.exp(x)+s.exp(y)), x-y])
check(chart.jacobian([x, y]).det(), -1, 1)
shift = x - chart[0]
check(s.Matrix([x+shift, y+shift]).jacobian([x, y]).det(), 1, s.exp(shift))

# Minimum length lift and the rescaling determinant on an observed subspace.
A = s.Matrix([[2, 0, 0], [1, 3, 1]])
lift = A.T * (A*A.T).inv()
projection = lift*A
if A*lift != s.eye(2) or projection**2 != projection or projection.T != projection:
    raise AssertionError("visible subspace")
change = s.eye(3) + (s.exp(-d/2)-1)*projection
check(change.det(), s.exp(-d), s.exp(-3*d/2))
if s.simplify(s.exp(d/2)*A*change-A) != s.zeros(2, 3):
    raise AssertionError("fixed effects under a change of SD")

# Prior shift along a direction of fixed predictor, including prior mean.
m, h, k, p = s.symbols("m h k p", real=True)
cost = ((z-h*d)**2+p*(x+k*d-m)**2)/2
check(cost.diff(d, 2), h**2+p*k**2, h**2-p*k**2)
check(-cost.diff(d).subs(d, 0), h*z+p*k*(m-x), h*z-p*k*x)

# Independent normals given their sum and shifts between groupings.
r, t = s.symbols("r t", positive=True)
D = r**2+t**2
u, v = r*x/D+t*z, t*x/D-r*z
check(r*u+t*v, x, r*u-t*v)
check(u**2+v**2, x**2/D+D*z**2, x**2/D+z**2)
cost = (r*(x+d)**2 + t*(y-k*d)**2)/2
check(cost.diff(d, 2), r+t*k**2, r+t*k)
check(-cost.diff(d).subs(d, 0), t*k*y-r*x, t*k*y+r*x)

# Project the remainder of two effects onto the direction orthogonal
# to (1, 1). Its density is in units of the normalized contrast.
density = a*b*(1/a+1/b)/2
check(density, (a+b)/2, a*b)
coord = s.Matrix([x+h*d, z/s.sqrt(2)-k*d, -z/s.sqrt(2)-k*d])
check(coord.jacobian([x, z, d]).det()**2, 2*k**2, 1)

# Trading sampled and integrated variances at fixed standardized q.
effect = m + z/s.sqrt(p)
innovation = effect/(k*s.sqrt(a))
check(innovation.diff(z)**2, 1/(k*k*a*p), 1/(k*k*a))
print("Effect identities and negative controls passed.")

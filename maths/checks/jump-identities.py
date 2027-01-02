"""Independent change-of-variable and balance checks for model jumps."""
import sympy as s


def check(target, value, wrong):
    if s.simplify(target - value) != 0 or s.simplify(target - wrong) == 0:
        raise AssertionError((target, value, wrong))


# Differentiate the inverse charts rather than their log determinants.
u, v, a, b = s.symbols("u v a b", real=True)
x = a + (b-a)/(1+s.exp(-u))
check(x.diff(u), (x-a)*(b-x)/(b-a), 1)
check((a+s.exp(u)).diff(u), s.exp(u), 1)
check(-(b-s.exp(u)).diff(u), s.exp(u), 1)
p = s.Matrix([s.exp(u), s.exp(v), 1]) / (1+s.exp(u)+s.exp(v))
check(p[:2, :].jacobian([u, v]).det(), s.prod(p), p[0]*p[1])

# A fixed reporting weight below one threshold. Differentiate the
# normalized selected log likelihood in the original innovation.
z, y, m, l, w, t, sign = s.symbols("z y m l w t sign", real=True)
r = s.symbols("r", positive=True)
mean = m+l*z
standard = (sign*mean-t)*r
mass = w + (1-w)*(1+s.erf(standard/s.sqrt(2)))/2
first = (1-w)*s.exp(-standard**2/2)/s.sqrt(2*s.pi)
second = -standard*first
log_target = -(z**2 + r**2*(y-mean)**2)/2 - s.log(mass)
q = 1+l**2*r**2
linear = l*r**2*(y-m)
change = sign*l*r*first/mass
# Check the two derivatives of the normalizer separately to avoid expanding
# the whole exponential polynomial.
check(mass.diff(z), sign*l*r*first, -sign*l*r*first)
check(mass.diff(z, 2), (sign*l*r)**2*second, 0)
score = linear-q*z-change
curvature = q + (sign*l*r)**2*second/mass - change**2
check(s.expand(log_target.diff(z)-score), 0, change)
check(s.expand(-score.diff(z)-curvature), 0, change**2)

# Conditional and marginal precision of a correlated normal are different.
Q = s.Matrix([[4, 2], [2, 3]])
quad = (s.Matrix([u-a, -b]).T * Q * s.Matrix([u-a, -b]))[0]
check(s.solve(quad.diff(u), u)[0], a + b/2, a - b/2)
check(1/Q.inv()[0, 0], s.Rational(8, 3), Q[0, 0])
check(s.gamma(s.Rational(9, 2))/(s.sqrt(8*s.pi)*s.gamma(4)), 35*s.sqrt(2)/128, 1)
# One shared coin gives two product terms rather than four.
n1, n2, t1, t2 = s.symbols("n1 n2 t1 t2", positive=True)
normal, heavy = s.Rational(9, 10), s.Rational(1, 10)
h = normal*n1*n2 + heavy*t1*t2
check(h, (9*n1*n2+t1*t2)/10, (normal*n1+heavy*t1)*(normal*n2+heavy*t2))

# Compare full forward and reverse flows before marginalizing dormant priors.
px, py, jx, jy, wx, wy, qx, qy, hx, hy, dx, dy = s.symbols(
    "px py jx jy wx wy qx qy hx hy dx dy", positive=True)
forward = px*jx*dx * wy*qy*hy*dy
reverse = py*jy*dy * wx*qx*hx*dx
ratio = ((py*jy/hy)/(px*jx/hx)) * (wx*qx)/(wy*qy)
for wrong in (ratio/hx, ratio*hy, ratio*jx/jy, ratio*(wy/wx)**2):
    check(reverse/forward, ratio, wrong)
print("Jump identities and negative controls passed.")

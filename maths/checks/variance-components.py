"""Change of variables and balance identities for the Gaussian sampler."""
import sympy as s


def check(label, actual, expected, wrong):
    if s.simplify(actual - expected) != 0:
        raise ArithmeticError(label)
    if s.simplify(actual - wrong) == 0:
        raise ArithmeticError("Missed deliberate error in " + label)
    print("ok", label)


v, w, p, k, t, u, a, b = s.symbols("v w p k t u a b", positive=True)
# Complete the Gaussian square at parent p and integrate the child.
d = 1 + v*w
center = (p + v*k)/d
log_kernel = k*a - w*a*a/2 - (a-p)**2/(2*v)
constant = (v*k*k/2 + p*k - w*p*p/2)/d
check("normal message", log_kernel + d*(a-center)**2/(2*v), constant, constant*d)
check("normalizer squared", (1/v)/(w + 1/v), 1/d, d)
# Nested attenuation is the derivative of the outgoing score in a leaf score.
parent = (k/d + b)/(1 + u*(w/d + a))
check("path", parent.diff(k), 1/(d*(1+u*(w/d+a))), 1/d)
# With two equal children the least-attenuated contrast is orthogonal
# to the common mean. The mean direction retains the path product.
covariance = (1+v)*s.eye(2)+u*s.ones(2,2)
mean_precision = (s.ones(1,2)*covariance.inv()*s.ones(2,1))[0]/2
child = 1/(1+v)
check("common mean precision", mean_precision, child/(1+2*u*child), child)
for amounts in ([v], [v,a], [v,a,b]):
    h = sum(amounts)
    f = s.Matrix([s.log(h)] + [x/h for x in amounts[:-1]])
    det = f.jacobian(amounts).det()*s.prod(amounts)
    expected = s.prod(amounts)/h**len(amounts)
    check(f"partition of {len(amounts)}", det**2, expected**2, (expected*h)**2)

# A reversible marginal transition transports the conditional gate law.
# The two masses of each variance include its prior and the likelihood.
forward = (a+b)*v/(w+p)
check("gate balance", a*v*p/(w+p), p*forward*a/(a+b), p*forward*b/(a+b))

for gate in (0, 1):
    y = s.Matrix([s.log(p + gate*v), s.log(v/p)])
    check(f"exchange gate {gate}", y.jacobian([v,p]).det()*v*p, -1, -v)
    r = s.exp(t)
    phi = a/(1+gate*r)
    check(f"exchange inverse {gate}", phi + gate*phi*r, a, a*r)
# Uniform angle, t = 2 log(tan(angle)). The MH ratio uses q(t)/q(u).
q = s.atan(s.exp(t/2)).diff(t)
ratio = s.exp((t-u)/2)*(1+s.exp(u))/(1+s.exp(t))
check("independent angle", q/q.subs(t,u), ratio, 1/ratio)
check("log reciprocal shape", s.exp(t).diff(t), s.exp(t), 1)
check("translated intercept", (b+(v-u)/2).diff(b), 1, v/u)

# The standardized residual is the same at both ends of a row proposal.
z, c = s.symbols("z c", real=True)
def warp(x, skew, clip):
    return x + skew*(2+clip*(2*x-clip))


for clip in (-3,z,3):
    old = a*warp(z,c,clip)
    new = b*warp(z,k,clip)
    jac = b*(1+2*k*clip)/(a*(1+2*c*clip))
    check(f"row transport {clip}", new.diff(z)/old.diff(z), jac, 1/jac)
for edge in (-3,3):
    check(f"tail splice {edge}", (warp(z,c,z)-warp(z,c,edge)).subs(z,edge), 0, c)
    inverse = edge + (warp(z,c,edge)-warp(edge,c,edge))/(1+2*c*edge)
    check(f"tail inverse {edge}", inverse, z, z+edge)
root = 2*(z-2*c)/(1+s.sqrt(1+4*c*(z-2*c)))
check("central inverse", warp(root,c,root), z, z+2*c)
# Pull the NB2 score back through eta = base + sd*z.
mu = s.exp(b+a*z)
logpost = k*s.log(mu)-(k+1/p)*s.log(1+p*mu)-z*z/2
check("row gradient", logpost.diff(z), a*(k-mu)/(1+p*mu)-z, a*(k-mu)-z)
check("row precision", -logpost.diff(z,2), 1+a*a*(1+p*k)*mu/(1+p*mu)**2, 1+a*a*mu)
f = 1/(1+p*mu)
precision = 1+a*a*(1+p*k)*mu*f*f
skew = (2*f-1)*a*(1-precision)
check("row third derivative", logpost.diff(z,3), skew, -skew)

# For either sign, use magnitudes a and b. The proposal precision is 1/25.
check("coefficient Jacobian", s.log((b/p)**2).diff(b), 2/b, 2*b)
logq = lambda x: k*x - w*x*x/2 - x*x/50
change = k*(b-a) - w*(b*b-a*a)/2 + logq(a)-logq(b)
check("Gaussian proposal", change, (b*b-a*a)/50, (a*a-b*b)/50)
stretch = s.Matrix([u+2*t, b*s.exp(t)])
check("intercept stretch", stretch.jacobian([u,b]).det(), s.exp(t), 1)

# In the SD/correlation move, s^2+t^2 and t^2*rho stay fixed.
x, y, rho = s.symbols("x y rho", real=True)
orbit = s.Matrix([s.exp(2*x)+s.exp(2*y),rho*s.exp(2*y),rho])
check("correlation orbit", orbit.jacobian([x,y,rho]).det()/(4*rho*s.exp(2*y)),s.exp(2*x),1)

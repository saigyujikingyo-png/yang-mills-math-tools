"""Exact rational checks for center-even scalar trials on the one-site spatial torus."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod

import sympy as sp


def gaussian_moment(shape, k):
    return prod((shape+i for i in range(k)), start=F(1))


def quaternion_product(p, q):
    a, x, y, z = p
    b, u, v, w = q
    return (a*b-x*u-y*v-z*w, a*u+b*x+y*w-z*v,
            a*v+b*y+z*u-x*w, a*w+b*z+x*v-y*u)


def check_plaquette():
    def unit(v):
        norm = sum(a*a for a in v)
        return tuple(x/(1+norm) for x in (1-norm, *(2*i for i in v)))

    def inverse(q):
        return (q[0],-q[1],-q[2],-q[3])

    directions = [(F(2,3),F(1,5),F(-4,9)),(F(-2),F(3,10),F(4,7)),(F(0),F(1),F(0))]
    for a,b in combinations(map(unit,directions),2):
        loop = quaternion_product(quaternion_product(a,b),quaternion_product(inverse(a),inverse(b)))
        crossed = [a[i+1]*b[j+1]-a[j+1]*b[i+1] for i,j in combinations(range(3),2)]
        assert 1-loop[0] == 2*sum(x*x for x in crossed)


def check_limit():
    alpha = sp.symbols("alpha", positive=True)
    nu = sp.Rational(9,2)
    t = sp.symbols("t")

    def average(expr):
        return sp.expand(sum(c*sp.rf(nu,k) for (k,),c in sp.Poly(expr,t).terms()))

    b = sp.Matrix([1,(t-nu)/sp.sqrt(nu)])
    slope = b.diff(t)-b/2
    gram = (b*b.T).applyfunc(average)
    kinetic = (2*alpha*t*slope*slope.T).applyfunc(average)
    magnetic = (sp.Rational(4,11)*t**2/alpha**2*b*b.T).applyfunc(average)
    matrix = sp.simplify(kinetic+magnetic)
    assert gram == sp.eye(2)
    assert matrix.subs(alpha,2) == sp.diag(sp.Rational(27,4),sp.Rational(47,4))
    upper = (3953+sp.sqrt(1090182))/432
    assert upper in matrix.subs(alpha,sp.Rational(9,4)).eigenvals()
    assert upper < sp.Rational(1157,100)
    print(f"limsup scaled ground defect <= 27/4, second defect <= {float(upper):.9f}")


def radial_moment(m, z, order=3):
    """Enclose the raw v^m exp(-v) weighted Haar moment, in common units."""
    g = lambda k: gaussian_moment(F(3,2),k)
    coeffs = [F(comb(2*j,j),4**j*z**j) for j in range(order+1)]
    regular = sum(c*g(m+j) for j,c in enumerate(coeffs))
    # Lower tail extension of the polynomial and upper tail of the singular density.
    n = 32
    exp_quarter = factorial(n)/(z/4)**n
    exp_half = factorial(n)/(z/2)**n
    missing = exp_quarter*sum(3*c*2**(m+j)*g(m+j) for j,c in enumerate(coeffs))
    singular = 4*z**(m+2)*exp_half
    return (regular-missing,
            regular+2*g(m+order+1)/z**(order+1)+singular)


def integrate_interval(expr, variables, moments):
    lo = F(0)
    hi = F(0)
    for powers, value in sp.Poly(expr,*variables,domain=sp.QQ).terms():
        c = F(int(value.p),int(value.q))
        low = prod(moments[k][0] for k in powers)
        high = prod(moments[k][1] for k in powers)
        assert low > 0
        if c < 0:
            low,high = high,low
        lo += c*low
        hi += c*high
    return lo,hi


def finite_certificate(base):
    """beta=base^6 makes epsilon, z and the form-comparison tolerance rational."""
    beta = base**6
    eps = F(1,base**2)
    eta = F(1,base)
    z = F(9,4)/eps**2
    sigma2 = F(1,beta)+F(15,8*beta**2)
    variables = sp.symbols("v0 v1 v2")
    total = sum(variables)
    pairs = [i*j for i,j in combinations(variables,2)]
    price = F(4,3)/z**2*sum(pairs)
    price2 = (F(32,15)*sum(a**2 for a in pairs)
              +F(32,9)*sum(a*b for a,b in combinations(pairs,2)))/z**4
    grad = 4*z*total-4*sum(v**2 for v in variables)
    trial = (sp.Integer(1),total-sp.Rational(9,2))
    deriv = (-trial[0]/2,1-trial[1]/2)
    moments = [radial_moment(m,z) for m in range(7)]
    gram,energy = {},{}
    for i,j in [(0,0),(0,1),(1,1)]:
        square = trial[i]*trial[j]
        form = (beta*price+(1+1/eta)*F(beta**2,4)*price2)*square
        form += (1+eta)*sigma2/2*grad*deriv[i]*deriv[j]
        gram[i,j] = integrate_interval(square,variables,moments)
        energy[i,j] = integrate_interval(form,variables,moments)

    def beyond(value):
        diff = {k:(value*eps*s[0]-energy[k][1],value*eps*s[1]-energy[k][0])
                for k,s in gram.items()}
        a,b = diff[0,0][0],diff[1,1][0]
        off = max(abs(i) for i in diff[0,1])
        return a>0 and b>0 and a*b>off**2

    lo,hi = 0,100000
    assert beyond(F(hi,1000))
    while lo+1 < hi:
        mid = (lo+hi)//2
        if beyond(F(mid,1000)):
            hi = mid
        else:
            lo = mid
    constant = F(hi,1000)
    assert beyond(constant)
    lower = 1-eps*constant
    print(f"beta={beta:>10}, scaled second defect < {float(constant):.3f}, "
          f"lambda1 > {lower} = {float(lower):.9f}")


if __name__ == "__main__":
    check_plaquette()
    check_limit()
    for base in (5,10,20,100):
        finite_certificate(base)

"""SU(2) two-link conditional means. Standard library, integer interval endpoints.

The only float operation in this module formats optional display information.
Inputs are exact rational coordinates, not uncertain measurements.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
from math import ceil, factorial
from typing import NamedTuple


def global_tail(beta, length: int, degree: int, cells_per_site=2):
    """Return (per-block error in the dimensionless score, full XY error).

    Two independent samples of an interpolated pair. 2*L^3 blocks per seam.
    A block has one mixed term and two linear terms, all of norm <=1.
    The local estimate and the whole estimate are clipped to their exact ranges.
    None means this particular majorant cannot certify the denominator.
    """
    b = F(beta)
    if b < 0 or length < 1 or degree < 0 or cells_per_site < 1:
        raise ValueError("invalid tail parameters")
    n = degree + 1
    q = b * (n + 2) / (2 * (n + 1)**2)
    if q >= 1:
        return None
    r = F(1)
    for i in range(1, n):
        r *= min(F(1), 3*b/(i + 1))
    p = r * min(F(1), 3*b/(n + 1))
    d = (n + 1) * (b/2)**n / factorial(n)
    d *= F(68, 25)**ceil(b + b*b/(4*(n+2))) / (1 - q)
    if p*p*d >= 1:
        return None
    per = (r*r + 4*p*r + 3*p*p)*d/(1 - p*p*d)
    return per, 48*cells_per_site*b*b*length**6*per


def choose(beta, length: int, budget=F(1, 10**14)):
    """Search in a monotone tail. No claim of minimal degree over other bounds."""
    beta, budget = F(beta), F(budget)
    if beta < 0 or budget <= 0 or length < 1:
        raise ValueError("positive length and budget, nonnegative beta required")
    def passes(j):
        v = global_tail(beta, length, j)
        return v is not None and v[1] < budget
    a, b = -1, max(1, 2*ceil(beta))
    while not passes(b):
        b *= 2
    while b-a > 1:
        c = (a+b)//2
        if passes(c):
            b = c
        else:
            a = c
    return b


def decimal_upper(r, digits=8):
    """Outward decimal string, including very small or very large rationals."""
    x = F(r)
    if x == 0:
        return "0"
    if x < 0:
        raise ValueError("nonnegative error required")
    e = (x.numerator.bit_length()-x.denominator.bit_length()) * 30103 // 100000
    while x < F(10)**e:
        e -= 1
    while x >= F(10)**(e+1):
        e += 1
    raw = str(ceil(x*F(10)**(digits-1-e)))
    if len(raw) > digits:
        raw, e = raw[:-1], e+1
    return raw[0]+"."+raw[1:]+"e"+str(e)


class Box(NamedTuple):
    lo: int
    hi: int


class Grid:
    def __init__(self, bits):
        if bits < 24:
            raise ValueError("need at least 24 fractional bits")
        self.scale = 1 << bits
    def scalar(self, v):
        x = self.scale * F(v)
        return Box(x // 1, ceil(x))
    @staticmethod
    def add(x, y):
        return Box(x.lo+y.lo, x.hi+y.hi)
    @staticmethod
    def neg(x):
        return Box(-x.hi, -x.lo)
    def mul(self, x, y):
        candidates = (x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi)
        return Box(min(candidates)//self.scale, -((-max(candidates))//self.scale))
    def reciprocal(self, x):
        if x.lo <= 0:
            raise ArithmeticError("denominator touches zero, increase precision")
        return Box(self.scale**2 // x.hi, -((-self.scale**2)//x.lo))
    def product(self, *factors):
        z = self.scalar(1)
        for arg in factors:
            z = self.mul(z, arg)
        return z
    def sum(self, *args):
        return Box(sum(x.lo for x in args),sum(x.hi for x in args))
    def ratios(self, norm2, n, depth, weight=1):
        # I_(k+1)(sqrt(s)) / (sqrt(s) I_k(sqrt(s))).
        if depth < n or norm2 < 0:
            raise ValueError("continued-fraction depth or squared norm")
        table = [self.scalar(1)]*(n+1)
        s = self.scalar(norm2)
        u = Box(0, self.scalar(F(1,2*(depth+2))).hi)
        for k in range(depth,0,-1):
            u = self.reciprocal(self.add(self.scalar(2*(k+1)),self.mul(s,u)))
            if k <= n:
                table[k] = self.mul(self.scalar(weight),u)
        for k in range(2,n+1):
            table[k] = self.mul(table[k],table[k-1])
        return table


def vec(x):
    if len(x) != 4:
        raise ValueError("expected four real coordinates")
    return tuple(map(F,x))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def enclose(beta, left, right, gamma, da, db, sign, degree, bits=256, extra=56):
    """Interval for E[sign u.v + da.u + db.v] incl. harmonic tail.

    Pins left,right and mixed coupling gamma are already multiplied by beta.
    """
    a,b,d,e = map(vec,(left,right,da,db))
    beta,gamma,sign = map(F,(beta,gamma,sign))
    s,t = dot(a,a),dot(b,b)
    if (max(s,t) > (6*beta)**2 or max(dot(d,d),dot(e,e)) > 1
            or abs(sign)>1 or abs(gamma)>beta):
        raise ValueError("violates the pin, mixed, or linear coefficient envelope")
    tail = global_tail(beta,1,degree)
    if tail is None:
        raise ArithmeticError("choose a higher harmonic degree")
    g = Grid(bits)
    c, mul, prod, add, neg = g.scalar, g.mul, g.product, g.sum, g.neg
    n = degree+1
    # Constant scales keep both the normalized U recurrence and the ratios in range.
    from math import isqrt
    def above(x):
        q = isqrt(x//1)
        return max(1,q+int(q*q < x))
    scale_a, scale_b, scale_g = [above(z) for z in (s,t,gamma**2)]
    r, l, j = (g.ratios(z,n,n+extra,k) for z,k in
               ((s,scale_a),(t,scale_b),(gamma**2,scale_g)))
    size = scale_a*scale_b
    # G_i = |a|^i |b|^i U_i((a.b)/(|a||b|)); no division by a pin length.
    x,y = c(2*dot(a,b)/size),c(-s*t/size**2)
    xp,yp = c(2*(dot(d,b)+dot(a,e))/size),c(-2*(dot(d,a)*t+dot(e,b)*s)/size**2)
    G, Gp = [c(1),x],[c(0),xp]
    for _ in range(2,n+1):
        Gp.append(add(mul(xp,G[-1]),mul(x,Gp[-1]),mul(yp,G[-2]),mul(y,Gp[-2])))
        G.append(add(mul(x,G[-1]),mul(y,G[-2])))
    V = [prod(r[i],l[i],G[i]) for i in range(n+1)]
    denom, numer = c(0), c(0)
    for i in range(n):
        coeff = mul(c((i+1)*(gamma/scale_g)**i),j[i])
        spatial = add(prod(c(dot(a,d)/scale_a),r[i+1],l[i],G[i]),
                      prod(c(dot(b,e)/scale_b),r[i],l[i+1],G[i]),prod(r[i],l[i],Gp[i]))
        mixed = mul(c(sign/2),add(V[i+1],V[i-1] if i else c(0)))
        numer = add(numer, mul(coeff,add(spatial,mixed)))
        denom = add(denom,mul(coeff,V[i]))
    z = mul(numer,g.reciprocal(denom))
    finite_width = F(z.hi-z.lo,g.scale)
    lo,hi = max(F(-3),F(z.lo,g.scale)-tail[0]),min(F(3),F(z.hi,g.scale)+tail[0])
    if lo > hi:
        raise ArithmeticError("broken interval")
    return lo,hi,finite_width


def adapt(beta,length,left,right,gamma,da,db,sign,budget=F(1,10**14)):
    """Uniform accounting for 2 L^3 blocks on each side. Safe closed intervals."""
    b = F(beta)
    target = F(budget)
    degree = choose(b,length,target/2)
    bits, extra = 128+2*degree,64
    for attempt in range(10):
        try:
            lo,hi,width = enclose(b,left,right,gamma,da,db,sign,degree,bits,extra)
            tail = global_tail(b,length,degree)[1]
            err = tail + 96*b*b*length**6*width/2
            if err < target:
                return (lo,hi),dict(degree=degree,bits=bits,extra=extra,
                                    rounds=attempt+1,whole_upper=decimal_upper(err))
        except ArithmeticError:
            pass
        bits,extra = 2*bits,2*extra
    raise ArithmeticError("interval was not resolved; do not use a midpoint")


if __name__=="__main__":
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("beta",type=F)
    cmd.add_argument("length",type=int)
    cmd.add_argument("--budget",type=F,default=F(1,10**14))
    cmd.add_argument("--degree",type=int)
    cfg=cmd.parse_args()
    j=cfg.degree if cfg.degree is not None else choose(cfg.beta,cfg.length,cfg.budget)
    value=global_tail(cfg.beta,cfg.length,j)
    print("degree",j,"envelope",decimal_upper(value[1]) if value else "uncertified",
          "below_budget",bool(value is not None and value[1]<cfg.budget))

"""Finite rational one-rectangle and one-circle bounds. No external dependencies."""
import argparse
import json
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def rat(x):
    require(type(x) in (int, str, Q), "use integer or quoted rational, never float")
    return Q(x)


def prob(x):
    x = rat(x)
    require(0 <= x <= 1, "probability outside [0,1]")
    return x


def root(x, upper=True, places=34):
    x = rat(x)
    require(x >= 0, "negative radicand")
    n, d = x.numerator, x.denominator
    s = 10**places
    k = isqrt(n*s*s//d)
    return Q(k + int(upper and k*k*d < n*s*s), s)


def log_hi(x, digits=28):
    """Directed log upper bound by argument reduction and positive atanh series."""
    x = rat(x)
    require(x >= 1, "a ratio below one violates the certificate")
    if x == 1:
        return Q()
    k = max(0, x.numerator.bit_length()-x.denominator.bit_length())
    if x < 2**k:
        k -= 1
    eps = Q(1, 10**(digits+4))
    scale = 10**(digits+6)
    def atanh(t):
        y = Q((t*scale).__ceil__(), scale)
        z = y
        a = 0
        j = 1
        while True:
            a += z/j
            z *= y*y
            j += 2
            rem = z/(j*(1-y*y))
            if rem <= eps:
                return a+rem
    v = 2*(k*atanh(Q(1, 3))+atanh((x-2**k)/(x+2**k)))
    return Q((v*10**digits).__ceil__(), 10**digits)


def rows(x):
    a = [list(map(prob, r)) for r in x]
    require(a and a[0] and all(len(r) == len(a[0]) for r in a), "ragged table")
    return a


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), Q())


def gram(x):
    return [[dot(i, j) for j in x] for i in x]


def product(x, y):
    return [[dot(i, j) for j in zip(*y)] for i in x]


def vecmat(x, v):
    return [dot(row, v) for row in x]


def matrix_power(a, n):
    require(n >= 1, "positive power required")
    r = a
    for _ in range(n-1):
        r = product(r, a)
    return r


def coarse(p, upper=True, vector=None):
    """AXES (20). Use upper or lower joint probability endpoints individually."""
    p = rows(p)
    total = sum(map(sum, p))
    require((total >= 1 if upper else total <= 1), "infeasible total mass")
    c = [[root(a, upper) for a in r] for r in p]
    b = gram(c)
    v = [Q(1)]*len(p) if vector is None else list(map(rat, vector))
    require(len(v) == len(p), "one vector entry per row")
    require(all(x > 0 for x in v) if upper else any(v) and min(v) >= 0,
            "positive Collatz or nonnegative nonzero Rayleigh vector required")
    r = vecmat(b, v)
    return min(Q(1), max(x/y for x,y in zip(r,v))) if upper else dot(r,v)/dot(v,v)


def exterior(w, d, h):
    require(type(h) is int and h >= 1, "positive integer degree required")
    coef = [Q(1)]+[Q()]*h
    for a, b in zip(w, d, strict=True):
        f = [Q(1), a]
        for j in range(2, h+1):
            f.append(a**j*min(b, b**(j-1)*(j-(j-1)*b))/factorial(j))
        coef = [dot(coef[:i+1], f[i::-1]) for i in range(h+1)]
    return coef[h]


def gate(weights, loss_upper, *, tag_rows_upper=None, affinity_upper=None, order=None):
    """GATE (2)-(5). Weights are exact, the other inputs are simultaneous upper bounds."""
    w = list(map(prob, weights))
    d = list(map(prob, loss_upper))
    k = len(w)
    require(w and sum(w) == 1 and min(w)>0 and len(d)==k, "invalid classes")
    require(tag_rows_upper is None or affinity_upper is None, "choose one overlap input")
    if tag_rows_upper is not None:
        p = rows(tag_rows_upper)
        require(len(p)==k and min(map(sum,p))>=1, "need conditional probability upper rows")
        a = gram([[root(x) for x in row] for row in p])
        a = [[min(Q(1), x) for x in row] for row in a]
    elif affinity_upper is not None:
        a = rows(affinity_upper)
        require(len(a)==len(a[0])==k and all(a[i][j]==a[j][i] for i in range(k)
                                                 for j in range(i)), "square symmetric overlaps required")
    else:
        a = [[Q(1)]*k for _ in range(k)]
    # The diagonal is unused. Set to one for the norm test below.
    for i in range(k):
        a[i][i]=Q(1)
    m = dot(w,w)
    D = sum(x*x*y for x,y in zip(w,d))
    U = m-D
    t = sum(w[i]*w[j]*w[l]*a[i][j]*a[j][l]*a[l][i]
            for i in range(k) for j in range(i) for l in range(j))*6
    base = sum(x**3 for x in w)-m*m
    within = sum(max(0,2*m-x)*x*x*y for x,y in zip(w,d))
    between = sum(max(0,3*w[i]+3*w[j]-4*m)*w[i]*w[j]*a[i][j]**2
                  for i in range(k) for j in range(i))
    top = min(Q(1),max(dot(row,w) for row in a))
    # diag(sqrt(w)) A diag(sqrt(w)) times sqrt(w) gives row sums (A w)_i.
    tail = sum(x*(min(y,(1-root(1-2*y,False))/2) if y<=Q(1,2) else y)
               for x,y in zip(w,d))
    h = k+1 if order is None else order
    eh = exterior(w,d,h)
    if h>k:
        eh = min(eh,tail/factorial(h-1))
    out = dict(groups=k, u_lower=U, largest_upper=top, tail_upper=tail,
               exterior_degree=h, exterior_upper=eh, mass_variance=base,
               within=within, between=between, triangle=t)
    if U == 0:
        return dict(out, H_upper=None, J_upper=None, expJ_minus_one_upper=None,
                    reason="No positive purity input")
    direct = (base+within+between+t)/U**2
    bound = min(direct,root(1/U)-1,top/U-1)
    require(bound>=0,"negative bound")
    return dict(out, H_upper=log_hi(1/U), drop_upper=log_hi(top/U),
                J_upper=log_hi(1+bound), triangle_bound=direct, expJ_minus_one_upper=bound)


def signed(rank, fair_loss_upper, *, nonnegative=False):
    require(type(rank)==int and rank>=1 and type(nonnegative)==bool, "rank or sign flag")
    b = prob(fair_loss_upper)
    low = 1-b*(1 if nonnegative else 2)
    if low<=0:
        return dict(tail_upper=Q(1), H_upper=None, J_upper=None, reason="No certified overlap")
    c = 1-low**2
    w = root(rank*c/(1-c))
    z = c*(1+w)**2*(2+w)**2/(1-c)**2
    return dict(tail_upper=c, u_lower=low**4/rank, H_upper=log_hi(rank/low**4),
                J_upper=log_hi(1+z), expJ_minus_one_upper=z)


def axes(lengths, long_joint_upper, *, trial_lower=None, long_vector=None,
         short_joint_lower=None, short_vector=None, short_log_cost=0):
    s, x, y, z = map(rat, lengths)
    require(0<s<min(x,y,z), "every space length must exceed the short length")
    require((trial_lower is None)!=(short_joint_lower is None), "one short-axis input required")
    upper = coarse(long_joint_upper, True, long_vector)
    B = rat(short_log_cost)
    require(B>=0, "negative log cost")
    if trial_lower is not None:
        require(B==0 and short_vector is None, "trial must already include all errors")
        lower = prob(trial_lower)
    else:
        lower = coarse(short_joint_lower, False, short_vector)
    require(lower>0 and upper>0, "no certified positive comparison")
    if upper < lower:
        # Can only accept explicitly budgeted lower-table inversions with independent evidence.
        raise ValueError("recheck lower vs upper and any discretization cost, no clipping")
    diff = log_hi(upper/lower)+B
    return dict(long_upper=upper, short_before_log_cost=lower, log_cost=B,
                axis_log_ratio_upper=diff,
                pressure_upper=diff/((x-s)*(y-s)*(z-s)))


def curves(ratio):
    r = rat(ratio)
    require(r>1, "long/short ratio must be greater than one")
    return dict(three_length_lower_factor=(max(0,r-2)/r)**2, ratio=r)


def bounds(x):
    require(type(x) is dict, "object required")
    opt = x.copy()
    rule = opt.pop("rule")
    # Use the correct stated interface. No input file can dispatch an arbitrary command.
    fun = {"groups":gate, "flat":signed, "axes":axes, "curve":curves}[rule]
    return fun(**opt)


def outward(v):
    if isinstance(v,Q):
        scale=10**18
        n=(v*scale).__floor__()
        h=(v*scale).__ceil__()
        def show(a):
            sign="-" if a<0 else ""
            a=abs(a)
            return f"{sign}{a//scale}.{a%scale:018d}"
        if v.numerator.bit_length()+v.denominator.bit_length()<=160 and len(str(v))<45:
            return str(v)
        return [show(n),show(h)]
    if isinstance(v,dict):
        return {k:outward(x) for k,x in v.items()}
    if isinstance(v,list):
        return [outward(x) for x in v]
    return v


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--exact",action="store_true")
    arg=p.parse_args()
    x=json.loads(arg.input.read_text())
    result=[bounds(i) for i in x] if isinstance(x,list) else bounds(x)
    print(json.dumps(result if arg.exact else outward(result), default=str, ensure_ascii=False, indent=2))


if __name__=="__main__":
    main()

"""Integer finite-volume Q8 Wilson comparison. Run with python3 -B rotor.py."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
from collections import Counter
from math import isqrt
import json
import numpy as np

UNIT = 10**35
SCALE = 10**12


def ceil(a, b):
    return -((-a) // b)


def log_unit(n, d):
    """Bounds scaled by UNIT on log(n/d), 1 <= n/d <= 2."""
    assert d <= n <= 2*d
    a, b = n-d, n+d
    # truncate down at each step. The error in a divided power
    # obeys err_next < 1 + err/9, hence < 2 units.
    x = (UNIT*a)//b
    total = 0
    steps = 40
    for j in range(steps):
        total += (2*x)//(2*j+1)
        x = (x*a*a)//(b*b)
    assert 9*UNIT < 4*3**(2*steps+1)
    return total, total+5*steps+1


LN2 = log_unit(2, 1)


@lru_cache(maxsize=10000)
def logint(n):
    assert isinstance(n, int) and n > 0
    k = n.bit_length()-1
    x = log_unit(n, 1 << k)
    return x[0]+k*LN2[0], x[1]+k*LN2[1]


def logq(q):
    a, b = logint(q.numerator), logint(q.denominator)
    return F(a[0]-b[1], UNIT), F(a[1]-b[0], UNIT)


def rootq(q):
    x = isqrt(q.numerator*UNIT**2//q.denominator)
    return F(x, UNIT), F(x+1, UNIT)


def cut(x):
    return x.numerator*SCALE//x.denominator


def interval(x, y):
    assert x <= y
    return [cut(x), -cut(-y)]


def signed_mul(x, y):
    # 0,1,2,3 = 1,i,j,k, plus 4 for a minus sign
    z = (x^y) & 4
    a, b = x & 3, y & 3
    if a and b and (a == b or b != 1+a % 3):
        z ^= 4
    return z | (a^b)


def wilson(b, labels=2):
    assert type(b) is int and b >= 2
    m = np.array([[signed_mul(i, j) for j in range(8)] for i in range(8)])
    inv = np.array([i ^ (4 if i & 3 else 0) for i in range(8)])
    tr = np.array([1, 0, 0, 0, -1, 0, 0, 0])
    conj = m[m, inv[:, None]]
    def orbit(a):
        return min(map(tuple, conj[:, a].tolist()))
    bins = Counter(orbit(a) for a in product(range(8), repeat=3))
    reps = np.array(sorted(bins))
    assert len(reps) == 176
    mult = np.array([bins[tuple(r)] for r in reps])
    mag = np.zeros(len(reps), int)
    for i, j in combinations(range(3), 2):
        a, c = reps[:, i], reps[:, j]
        mag += tr[m[m[a, c], inv[m[c, a]]]]
    E = np.zeros((len(reps), len(reps)), dtype=object)
    for k in range(8):
        electric = tr[m[reps[:, None, :], inv[conj[k, reps]][None, :, :]]].sum(-1)
        E += b**(electric+3).astype(object)
    assert np.array_equal(E, E.T)
    d = mult*(b**(mag+3).astype(object))
    Y = E*d[None, :]
    # W=4 times a stochastic two-bit rule
    corners = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
    assert labels in (1,2,3)
    if labels != 2:
        corners = np.array(list(product((-1,1),repeat=labels)))
    W = (1+tr[reps[:, :labels, None]]*corners.T).prod(1).astype(object)
    assert (W.sum(1) == 2**labels).all() and (W >= 0).all()
    return Y, W


def information(J):
    assert np.array_equal(J, J.T)
    weights = J.sum(1)
    z = weights.sum()
    assert type(z) is int and min(weights)>0 and min(J.flat)>0
    def terms(array, i):
        counts = Counter(array.flat)
        return sum(n*m*logint(n)[i] for n, m in counts.items())
    return tuple(F(terms(J, i) - 2*terms(weights, 1-i) + z*logint(z)[i], UNIT*z)
                 for i in (0, 1))


def exact_K(V, Z):
    # squared Perron root of the half-period transfer
    x = np.full(len(V), UNIT, dtype=object)
    for _ in range(45):
        y = V@x
        x = (UNIT*y)//max(y)
    assert min(x)>0
    vals = [F(t, u) for t, u in zip(V@x, x)]
    return interval(Z/max(vals)**2, Z/min(vals)**2)


def old(P, c0, c1):
    # flat Perron vectors, common cutoff ratio h. Primal and dual.
    def cost(h, direction):
        res = F(0)
        for a in P:
            if h*h*a < 1:
                res -= 4*a*logq(h*h*a)[1-direction]
        return res
    lo, hi = F(1), F(12)
    assert cost(lo, 0)>c1 and cost(hi, 1)<c0
    for _ in range(62):
        h = (lo+hi)/2
        if cost(h, 1) <= c0:
            hi = h
        elif cost(h, 0)>c1:
            lo = h
        else:
            raise AssertionError('need narrower log interval')
    # For v=1/(4 sqrt(P)), equality holds at e=min(1,h sqrt(P)), tau=h/4
    row_lo = sum(min(hi*a, rootq(a)[0]) for a in P)
    row_hi = sum(min(hi*a, rootq(a)[1]) for a in P)
    primal = row_hi
    dual = row_lo+(hi/8)*(cost(hi, 0)-c1)
    alt = sum((-1)**i*min(hi*a, rootq(a)[i % 2 ^ 1]) for i,a in enumerate(P))
    assert alt < -F(1,100) and dual>0
    return interval(1/primal**2, 1/dual**2), -cut(-alt)


def tangent(P, c, values):
    # all parameters are exact terminating decimals
    gamma, tau, kappa, ed, ea, eo = map(F, values.split())
    assert 0 < gamma < 1 and kappa >= 0
    omega = 1/(1/kappa+2*(1+1/gamma)) if kappa else F(0)
    assert tau>2*omega
    total = -tau*c/2
    for j, (a, eta, e) in enumerate(zip(P, (-kappa,0,omega,0), (ed,ea,eo,ea))):
        assert 0 < e <= 1
        W = (1-(-1)**j*gamma)/4
        v = W / rootq(a)[1]
        f = v*e-tau*logq(e)[1]+eta*(1-e*e)
        df = v-tau/e-2*eta*e
        total += 4*a*(f + min(-e*df, (1-e)*df))
    assert total>0
    return -cut(-1/total**2)


PARAMETERS = {
  2: ('.0251697 1.0086601 0 1 .9822677 .9601737',
      '.0235696 1.0032274 .0459450 .9991046 .9785044 .9698985'),
  4: ('.0383281 1.0098360 0 1 .9679686 .9221591',
      '.0383445 1.0033199 .0720500 .9985005 .9617074 .9399404'),
  8: ('.0476140 1.0100667 0 1 .9556480 .8838341',
      '.0503418 1.0040909 .0930851 .9981073 .9475270 .9087515'),
 12: ('.0508081 1.0086350 0 1 .9489065 .8610004',
      '.0557419 1.0037096 .1024918 .9979330 .9398600 .8897962'),
}


def evaluate(b):
    Y, W = wilson(b)
    V = np.linalg.matrix_power(Y, b)
    J = V*V.T
    Z = J.sum()
    R = W.T @ J @ W
    assert R.sum() == 16*Z
    assert all((np.roll(R[0],j) == row).all() for j,row in enumerate(R))
    P = tuple(F(x,16*Z) for x in R[0])
    assert P[1]==P[-1]
    true = exact_K(V,Z)
    i, j = information(J), information(R)
    c0,c1 = i[0]-j[1], i[1]-j[0]
    assert 0<c0<c1
    baseline, alt = old(P,c0,c1)
    psd, coupled = [tangent(P,c1,rule) for rule in PARAMETERS[b]]
    assert true[1] < coupled < psd < baseline[0]
    return dict(b=b,period=2*b,c=interval(c0,c1),reported_row=[cut(q) for q in P],
                K=true,baseline=baseline,alternating_upper=alt,psd=psd,coupled=coupled)


if __name__ == "__main__":
    print(json.dumps({"scale": SCALE, "outputs": [evaluate(b) for b in PARAMETERS]},
                     indent=2,sort_keys=True))

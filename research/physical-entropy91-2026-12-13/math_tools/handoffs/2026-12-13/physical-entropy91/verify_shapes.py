"""Exact test of the dual inequality, including every energy above zero.

The LP is not required. Python -O is not supported.
"""
from fractions import Fraction as F
from math import ceil, floor
from spectra import shapes, species, rows, Row
from pathlib import Path
import json
import sys


def tail_bound(terms, T, vol):
    """Cost b means integral of residual >= -b (1+y) including the tail."""
    if not terms:
        return F(0), 0, 0
    bits = 192
    H = 1 << bits
    t0 = min(t for t, p, q in terms)
    J = ceil(144*T/t0)
    scale = sum(abs(p)+abs(q) for t,p,q in terms)
    u = min(F(1), t0/2)
    assert T >= 6
    # For j >= J, ((T-t)/(T-u))^j <= exp(-72) <= 2^-100.
    # e^(7/10)>2 by terms of order zero to three.
    assert 1+F(7,10)+F(49,200)+F(343,6000)>2
    cost = 4*vol*scale/(u**4 * 2**100)
    # lower rounded coefficients and powers. Upper power uses ceil at each step
    data = [(floor(H*p),floor(H*q),a.numerator,a.denominator)
            for t,p,q in terms for a in [1-t/T]]
    lo, hi = [H]*len(data), [H]*len(data)
    bad = 0
    # Each bin is guarded by a separate Laplace moment.
    i, last = 0, 4*T
    while i < J:
        last = min(last,J)
        u = min(F(1),F(4*T,last))
        weight, best = H, F(0)
        d, e = (1-u/T).as_integer_ratio()
        # Each new v changes the base. The first term has index i, not 0.
        for _ in range(i):
            weight = weight*d//e
        assert weight > 0
        for j in range(i,last):
            s = 0
            for a,(p,q,n,m) in enumerate(data):
                v = (j+1)*p+q
                s += v*(lo[a] if v >= 0 else hi[a])
                lo[a] = lo[a]*n//m
                hi[a] = -((-hi[a]*n)//m)
            if s < 0:
                bad += 1
                best = max(best,F(-s,(j+1)*H*weight))
            weight = weight*d//e
            assert weight > 0
        cost += 4*vol*best/u**4
        i, last = last, 2*last
    return cost, J, bad


def certify(path, verbose=False):
    cfg = json.loads(Path(path).read_text())
    n, T, r = cfg['n'], cfg['T'], F(cfg['r'])
    assert n >= 1 and type(n) is int and cfg['depth'] in (0,1,2,3,10,11,12,13)
    assert all(F(v) > 0 for v in cfg['vel'])
    obj, sheet = rows(n,r,T,list(map(F,cfg['vel'])),cfg['depth'])
    # W(t) uses T even in q; recompute its power coefficients.  The larger
    # centre can create more velocity rows, so keep indices by physical label.
    _, wide = rows(n,r,2*T,list(map(F,cfg['vel'])),cfg['depth'])
    by_label = {rec[0]: rec for rec in wide}
    assert len(by_label) == len(wide)
    residual = obj
    for i,b in cfg['dual'].items():
        assert 0 <= int(i) < len(sheet) and type(b) is int
        name,row0,eq,pad = sheet[int(i)]
        _,row,eq2,pad2 = by_label[name]
        assert (row0.c,row0.y,eq,pad) == (row.c,row.y,eq2,pad2)
        w = F(b,cfg['scale'])
        assert eq or w >= 0
        residual = residual-w*row-abs(w)*pad
    error = F(0)
    cols = neg = 0
    assert all(j in species(n,cfg['depth']) for j,t in residual.a)
    for d in species(n,cfg['depth']):
        terms = [(t,p,q) for (j,t),(p,q) in residual.a.items() if j == d]
        # The input row table stays fixed. Only expand the final residual at 2T.
        assert all(0 < t <= T for t,_,_ in terms)
        price, J, bad = tail_bound(terms, 2*T, r**sum(d[:2]))
        if verbose and price:
            print(d,len(terms),J,bad,'cost',float(price))
        error += price
        cols += J
        neg += bad
    lower = residual.c-error
    paid = 1+error-residual.y
    assert paid > 0
    y = lower/paid
    # Normalized conditional pressure coefficient.
    coeff = (1+y)*F(3,4)
    if verbose:
        print('bounds',float(residual.c),float(residual.y),float(error),float(y),float(coeff))
    diagnostic = dict(shapes=len(shapes(n)), rows=len(sheet),
                      equalities=sum(eq for _,_,eq,_ in sheet),
                      active=len(cfg['dual']), degrees=cols, negative=neg,
                      residual12=floor(residual.c*10**12),
                      charge12=ceil(error*10**12),
                      guaranteed12=floor(coeff*10**12))
    return coeff, diagnostic


if __name__ == '__main__':
    assert __debug__
    if len(sys.argv)>1:
        for f in sys.argv[1:]:
            print(f, certify(f,len(sys.argv)==2)[1])
    else:
        for file,k in (("shape_dual.json",751035548429), ("shape_flux.json",779348232801)):
            b,info = certify(Path(__file__).with_name(file))
            assert b > F(k,10**12)
            print(file, json.dumps(info,sort_keys=True))

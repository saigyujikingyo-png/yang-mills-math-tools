"""Interval evaluation of <r^2> in the two low SO(3) representations."""
from fractions import Fraction as Q
from pathlib import Path
import sys
from math import isqrt

BASE = Path(__file__).resolve().parent
VECTORS = BASE.parent / 'small-numeric72'
sys.path.insert(0,str(VECTORS))
from trials import basis, gram, apply_h, image, inner, solve, factor

Z = 8*7**2*4
LIMITS = {'ground':Q('6.38'), 'tensor': Q('6.4')}
TAGS = [('ground', 0, 44), ('scalar',0,44), ('tensor',2,48)]


def data():
    lines = iter((VECTORS/'vectors.txt').read_text().splitlines())
    for name, spin, cut in TAGS:
        assert next(lines) == name
        w = {key:int(next(lines)) for key in basis(cut,spin)}
        if name != 'scalar':
            yield name, spin, cut, w
    assert next(lines,None) is None


def shift(w):
    # Multiply by |X|^2 * 7/2 in the Y coordinates of MOMENTS.
    return {(i+1,j,k,m): v for (i,j,k,m),v in w.items()}


def comb(*terms):
    total = {}
    for a,x in terms:
        for key, value in x.items():
            total[key] = total.get(key,0)+a*value
    return total


def coeffs(w):
    j = apply_h(w,7,4)
    norm = inner(w,w)
    mu = Q(inner(w,j),Z*norm)
    var = Q(inner(j,j),Z*Z*norm)-mu*mu
    r = Q(2*inner(w,shift(w)),7*norm)
    return j,norm,mu,var,r


def proposal(w):
    # Only a proposal. All subsequent checks use exact integer vectors.
    tags = list(w)
    n = len(tags)
    j,norm,mu,var,r = coeffs(w)
    assert norm > 0
    dot = [sum(gram(t,x)*a for x,a in w.items()) for t in tags]
    target = [sum(gram(t,x)*a for x,a in shift(w).items()) for t in tags]
    D = 10**100
    m = D*Z*mu.numerator//mu.denominator
    rr = D*Z*r.numerator//r.denominator
    rhs = [(2*D*Z*b)//7-rr*a for a,b in zip(dot,target)]
    matrix = []
    for i,t in enumerate(tags):
        h = image(t,7,4)
        matrix.append([D*sum(c*gram(x,u) for x,c in h.items())-m*gram(t,u)
                       + D*Z*dot[i]*dot[k]//norm for k,u in enumerate(tags[:i+1])])
    factor(matrix,D)
    # solve() solves with the scaled matrix and multiplies by D.
    sol = solve(matrix,rhs,D)
    return dict(zip(tags, (x//D for x in sol)))


def sqrt_up(x):
    assert x >= 0
    return Q(isqrt(int(x*10**60))+1,10**30)


def certify(name,w,t):
    j,norm,mu,var,r = coeffs(w)
    assert norm > 0 and var > 0
    sep = LIMITS[name]-mu
    assert sep > 0
    a = sqrt_up(var)/sep
    b = sqrt_up(var)+mu*a
    x = (b+sqrt_up(b*b+4*(a*b+a*a/8)))/2
    assert x*x >= (x+a)*b + a*a/8 and a < 1
    m = mu.numerator
    n = mu.denominator
    r0 = r.numerator
    r1 = r.denominator
    ht = apply_h(t,7,4)
    den = 7*r1*Z*n
    res = comb((2*r1*Z*n,shift(w)),(-7*r0*Z*n,w),(-7*r1*n,ht),(7*r1*Z*m,t))
    err = sqrt_up(Q(inner(res,res),norm*den**2))
    tn = sqrt_up(Q(inner(t,t),norm))
    cross = Q(inner(j,t),Z*norm)-mu*Q(inner(w,t),norm)
    delta = a*err + (var/sep)*tn
    # The terms in the following two quotients use the centered radial operator.
    low = min(r+(-2*cross-2*delta-r*k)/(1-k) for k in (Q(0),a*a))
    high = max(r+(-2*cross+2*delta+x*x-r*k)/(1-k) for k in (Q(0),a*a))
    print(name, 'r2 proposal, cross, norm, residual, delta, a, x, low, high')
    print(*(format(float(z),'.14g') for z in (r,cross,tn,err,delta,a,x,low,high)))
    return low, high


def main():
    path = BASE/'duals.txt'
    if sys.argv[1:] == ['--generate']:
        with path.open('w') as f:
            for name,spin,cut,w in data():
                print(name, *proposal(w).values(),sep='\n',file=f,flush=True)
                print('generated',name,flush=True)
    else:
        lines = iter(path.read_text().splitlines())
        tab = {}
        for name,spin,cut,w in data():
            assert next(lines)==name
            t = {key:int(next(lines)) for key in w}
            tab[name]=certify(name,w,t)
        assert next(lines,None) is None
        a,b = tab['ground']
        c,d = tab['tensor']
        assert Q("3.9014424743") < a < b < Q("3.9014424773")
        assert Q("5.9893126081") < c < d < Q("5.9893151525")
        assert Q("2.0878701308") < c-b < d-a < Q("2.0878726782")
        lo,hi = Q("0.1505233062938386"),Q("0.1505233062938387")
        assert Q("0.62854623") < 2*lo*(c-b) < 2*hi*(d-a) < Q("0.62854700")
        print('difference',float(c-b),float(d-a))
        print('energy coefficient in (-0.62854700,-0.62854623)')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()

"""Reproduce finite checks in the neutral Wilson growth note. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb


def multiplicity(labels):
    dist = Counter({0: 1})
    for a in labels:
        nxt = Counter()
        for b, count in dist.items():
            for t in range(abs(a-b), a+b+1, 2):
                nxt[t] += count
        dist = nxt
    return dist[0]


def exact_ranks():
    m = [multiplicity([1]*n+[2]*(6-n)) for n in range(7)]
    assert m == [15, 0, 9, 0, 6, 0, 5]
    for beta in (F("2.299188"), F("2.510363")):
        x = beta*9/8
        assert x*x+1 > F(23, 12)**2
    product32 = 1
    for n in range(0, 7, 2):
        product32 *= m[n]**comb(6, n)
    for L, i, j in [(4,311,301), (6,1054,1043)]:
        V = L**3
        bad = 3*L//2*F(2)**(3-V//4)+48*V*F(2)**(3-3*V//4)
        assert bad < F(1, 1000)
        r32 = 2**(32*(2*V-2))*product32**V
        assert 2**(32*i) < r32 < 2**(32*(i+1))
        # Compare without taking a nonintegral root or trusting a floating exponent.
        assert 1000*V % 32 == 0
        rhs = (999*4)**999 * product32**(1000*V//32)
        lhs = ((1000*48*V)**999 * 15**V) << (999*(j-2*V+2))
        assert lhs < rhs < lhs << 999
        print('neutral lower exponents, L', L, 'full',i,'E_g',j, 'exception <',bad)


def loop_check(L):
    path = 'xyyzzzXZYZYZ'
    u = (0,0,0)
    site = [u]
    for step in path:
        axis = 'xyz'.index(step.lower())
        u = tuple(v+((1 if step.islower() else -1) if j == axis else 0)
                  for j,v in enumerate(u))
        site.append(u)
    assert site[0] == site[-1] and len(set(site)) == 12
    orbits = set()
    for p in permutations(range(3)):
        for sign in product([-1,1], repeat=3):
            base = [tuple(sign[i]*v[p[i]] for i in range(3)) for v in site]
            for a,b,c in product(range(L),repeat=3):
                pts = [((x+a)%L*L+(y+b)%L)*L+(z+c)%L for x,y,z in base]
                assert len(set(pts)) == 12
                keys = frozenset(min(x,y)*L**3+max(x,y) for x,y in zip(pts,pts[1:]))
                assert len(keys) == 12 and keys not in orbits
                orbits.add(keys)
    assert len(orbits) == 48*L**3
    print('distinct unsigned marker edge sets, L',L,len(orbits))


def casimir_and_marker():
    # SU(2) fundamental character, C_n=n(n+2). Exact jump moments and reversibility.
    for n in range(513):
        x = n*(n+2)
        k = [(n+1,F(n+2,2*n+2)),(n-1,F(n,2*n+2))]
        assert sum(p for j,p in k) == 1
        assert sum(p*(j*(j+2)-x) for j,p in k) == 3
        assert sum(p*(j*(j+2)-x)**2 for j,p in k) == 4*x+9
        assert k[0][1]*(n+1)**2 == F(n+1,2*n+4)*(n+2)**2
        if n <= 12:
            assert multiplicity([n]*6) <= (n+1)**3
    # On the torus the density is 1-cos(2 theta), marker sqrt(2)cos(t theta).
    def haar(k):
        return (k == 0) - F(abs(k) == 2, 2)
    for j in range(33):
        t = 6*j+3
        for l in range(-6*j,6*j+1):
            for n in (t,2*t):
                assert haar(l+n)+haar(l-n) == 0
        t -= 1
        assert haar(6*j+t)+haar(6*j-t) != 0
    print('513 exact jump distributions, 33 SU(2) Fourier cutoffs and failures one step below')


def mul(a,b):
    bt = list(zip(*b))
    return [[sum(u*v for u,v in zip(row,col) if u and v) for col in bt] for row in a]


def many(*args):
    out = args[0]
    for a in args[1:]:
        out = mul(out,a)
    return out


def tr(a):
    return sum(row[i] for i,row in enumerate(a))


def powm(a,n):
    if n == 1:
        return a
    h = powm(a,n//2)
    sq = mul(h,h)
    return mul(sq,a) if n % 2 else sq


def marker_heat():
    # Two identical truncated Fourier circles, exchanged by C2. Multiplication
    # and electric convolution do not commute. Check true projected traces via
    # Tr((a tensor b) swap)=Tr(ab). This is an algebra check, not a Wilson lattice.
    idx = range(-6,7)
    for scale,shift,n in product((3,9),(3,4),(4,6,8)):
        m = [[F(2,3) if i==j else F(abs(i-j)==1,6) for j in idx] for i in idx]
        d = {l:F(1,1+scale*l*l) for l in idx}
        e = [[(i==j)*d[i] for j in idx] for i in idx]
        b = many(e,m,m,e)
        phip = [[int(i==j+shift and abs(j)<=1) for j in idx] for i in idx]
        tag = [[p*d[j]/d[i] for j,p in zip(idx,row)] for i,row in zip(idx,phip)]
        assert mul(e,tag)==mul(phip,e)
        assert mul(m,tag)!=mul(tag,m)
        a = list(zip(*tag))
        bp = powm(b,n-1)
        h = mul(b,bp)
        z = tr(h)**2
        target_trace = (z-tr(mul(h,h)))/2
        # T=(tag tensor I-I tensor tag) (I+swap)/2
        g = many(a,b,tag,bp)
        k,l = mul(a,h),many(b,tag,bp)
        lower = tr(g)*tr(h)-tr(k)*tr(l)+tr(mul(g,h))-tr(mul(k,l))
        assert lower > z/8
        assert 0 < target_trace < z/2
        norm_sq = 4*max(v*v for row in tag for v in row)
        assert lower**n <= norm_sq**n*target_trace*z**(n-1)
    print('12 rational noncommuting two-circle projected insertion and trace checks')


def tilt_and_count():
    def upper(t,delta):
        return F(1,1-t)**3-1-3*t*(1+delta)
    def lower(t,delta):
        return F(1,1+t)**3-1+3*t*(1-delta)
    for i in range(2,1001):
        delta = F(1,i)
        t = delta/8
        assert upper(t,delta)<0 and lower(t,delta)<0
    print('999 tilted two-tail comparisons')


if __name__ == '__main__':
    exact_ranks()
    loop_check(4)
    loop_check(6)
    casimir_and_marker()
    marker_heat()
    tilt_and_count()

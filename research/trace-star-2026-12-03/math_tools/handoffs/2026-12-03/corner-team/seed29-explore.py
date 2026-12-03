"""Exact checks for the spatial two-plaquette extension. Standard library only."""
from fractions import Fraction as Q
from math import factorial as fac, comb
from itertools import product


def add(p, q, a=1):
    r = [Q(0)] * max(len(p), len(q))
    for j, v in enumerate(p):
        r[j] += v
    for j, v in enumerate(q):
        r[j] += a * v
    return r


def mul(p, q):
    r = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i+j] += x * y
    return r


def chi(n):
    p, q = [Q(1)], [Q(0), Q(2)]
    for _ in range(n):
        p, q = q, add([0] + [2*x for x in q], p, -1)
    return p


def mean(p, haar=False):
    # arcsine and semicircle moments in the monomial basis
    return sum(p[2*i]*Q(comb(2*i, i), 4**i * ((i+1) if haar else 1))
               for i in range((len(p)+1)//2))


def check_pair(beta, m):
    e = [(-beta)**i / fac(i) for i in range(2*m+1)]
    z, u, a = [], [], []
    for j in [m, m+2]:
        f = mul(chi(j), e)
        aj, dj = mean(f), mean(f, True)
        assert dj == sum((j+1)*(beta/2)**(j+2*r)/(fac(r)*fac(j+r+1))
                         for r in range((2*m-j)//2+1))
        assert 1 <= aj <= 3**int(beta+1) and 0 < dj <= aj
        z.append([x/aj for x in f])
        u.append(dj/aj)
        a.append(aj)
    assert a[0] <= a[1] and 16*u[1] <= u[0]
    t = (1-u[1])/(u[0]-u[1])
    assert 1 <= t <= 2/u[0]
    for w in (Q(1), t):
        h = add(add([1], z[0], -w), z[1], w-1)
        assert mean(h) == 0
        ha = mean(h, True)
        assert ha == (1-u[0] if w == 1 else 0)
        assert mean(mul(h, h), True) > ha*ha
    return 1


def orders(beta, n, k, strong):
    b, g, a, r = 3, Q(1,36), Q(5,2), Q(1,2870)
    lam = g**4*(1-r**4)*r**(4*n)/(2*a**6)
    for m in range(2*b, 2002, 2):
        def bound(j):
            return 3**b*(j+1)*((Q(5*b,2)**j/fac(j+1))**4 +
                                Q(b**(2*m+1),fac(2*m+1)))
        t = 4*3**b*fac(m)*(2/beta)**m if strong else 1
        eps = t*max(bound(m), bound(m+2))
        if 4*k*eps**2 <= 1 and 8*k*a*beta*eps <= lam:
            # square the pairing error bound and the normalized response bound
            assert 2*k*k*a*a*eps**2/beta**2 <= lam**2/(32*beta**4)
            return m
    raise ArithmeticError("order budget exhausted")


def face(base, a, b):
    def up(k):
        return tuple(x+(i==k) for i, x in enumerate(base))
    return frozenset(((base, a), (base, b), (up(a), b), (up(b), a)))


def geometry():
    # coordinates t,x,y,z. Check all plaquettes touching any edge in the test.
    plaquettes = [face(v, a, b) for v in product(range(-1, 2), range(-4, 5),
                  range(-1, 3), range(-1, 5)) for a in range(4) for b in range(a+1, 4)]
    def block(x, z):
        return face((0, x, 0, z), 2, 3)
    target = block(0, 2)
    assert sum(len(target & f) > 1 for f in plaquettes) == 1
    assert all(sum(e in f for f in plaquettes) == 6 for e in target)
    for x in range(1, 4):
        other = block(x, 2)
        assert any(f & target and f & other for f in plaquettes) == (x == 1)
        assert not block(x, 0) & target
    for parity in (0, 1):
        private = {((0,x,0,z),3) for x in range(-3,4) if x%2 == parity
                   for z in (0,2)}
        assert max(len(f & private) for f in plaquettes) == 1


def orthogonal():
    # Two nonuniform conditional product pairs. Keep the full additive subspace.
    pp = [Q(1,3), Q(2,5), Q(3,7), Q(1,2)]
    b = [Q(2,7), Q(-5,9)]
    sq, cross = Q(0), [Q(0)]*5
    for x in product((0,1), repeat=4):
        wt = Q(1)
        for i, y in enumerate(x):
            wt *= pp[i] if y else 1-pp[i]
        mix = sum(b[i]*(x[2*i]-pp[2*i])*(x[2*i+1]-pp[2*i+1]) for i in range(2))
        sq += wt*mix*mix
        for j, y in enumerate((1,)+x):
            cross[j] += wt*mix*y
    assert not any(cross)
    v = [x*(1-x) for x in pp]
    assert sq == sum(b[i]**2*v[2*i]*v[2*i+1] for i in range(2))


def main():
    num = sum(check_pair(beta, m) for beta in [Q(2), Q(5,2), Q(3), Q(4)]
              for m in [8, 10, 12, 16])
    for j in range(1, 32):
        for i in range(25):
            # Compare the coefficients of I_(j+1) and I_1 after the shift.
            assert Q(fac(i+1),fac(i+j+1)) <= Q(1,fac(j+1))
    geometry()
    orthogonal()
    print("exact polynomial pairs", num, "geometry, character bound and variance OK")
    for n, k in [(0,1), (1,1), (3,3), (8,4), (20,10)]:
        vals = [orders(Q(2), n, k, s) for s in (False, True)]
        print("basic beta=2 b=3 n=%d k=%d orders=%s" % (n,k,vals))


if __name__ == "__main__":
    main()

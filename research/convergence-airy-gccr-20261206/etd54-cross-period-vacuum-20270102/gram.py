"""Finite checks for GM. Requires NumPy. No Wilson simulation."""
from fractions import Fraction as F
import math
import numpy as np


def logdet(a):
    sign, value = np.linalg.slogdet(a)
    assert sign > 0
    return value


def gram(data, radius):
    n = len(data)
    diag = np.diag(data)
    # Gram with a nonuniform row weight and identity-completed inactive sites.
    d = np.eye(n) - np.roll(np.eye(n), 1, axis=1)
    proj = np.diag(np.array(data) > .51)
    a = np.eye(n) + proj @ d.T @ diag @ d @ proj
    r = np.zeros_like(a)
    for i in range(n):
        w = (np.arange(-radius, radius + 1) + i) % n
        # Compress the full precision, never cut the rows crossing this window.
        r[w, i] = np.linalg.inv(a[np.ix_(w, w)])[:, radius]
    c = (r + r.T)/2
    e = a @ c - np.eye(n)
    assert min(np.linalg.eigvalsh(c)) > 0 and np.linalg.norm(e, 2) < .5
    flat = np.eye(n) + d.T @ d
    packed = (-logdet(flat) - (logdet(a)-logdet(flat)) + logdet(np.eye(n)+e))/2
    assert abs(packed - logdet(c)/2) < 1e-11
    return a, c, e


def tail(a, b, width):
    # WD1 after summing over one of two periods. No translation invariance
    # within the small period is assumed.
    p = len(a)
    spec = np.r_[np.linalg.eigvalsh(a), np.linalg.eigvalsh(b)]
    l, u = spec.min(), spec.max()
    rho = (math.sqrt(u)-math.sqrt(l))/(math.sqrt(u)+math.sqrt(l))
    k = math.ceil(p/width)
    error = abs(2*logdet(a)-logdet(b))
    assert error <= 8*p*rho**k/(k*(1-rho)) + 1e-10
    return error


def matrix_checks():
    rng = np.random.default_rng(804)
    checks = asym = 0
    for p in [9, 12, 16, 21]:
        for radius in [1, 2]:
            for _ in range(4):
                data = rng.uniform(.25, 1, p)
                a, c, e = gram(data, radius)
                b, d, f = gram(np.tile(data, 2), radius)
                asym += int(np.linalg.norm(e-e.T) > 1e-9)
                tail(a, b, 1)
                tail(c, d, radius)
                k = math.ceil(p/(radius+1))
                for j in range(1, k):
                    assert abs(2*np.trace(np.linalg.matrix_power(e, j)) -
                               np.trace(np.linalg.matrix_power(f, j))) < 1e-11
                    checks += 1
                eta = max(np.linalg.norm(e, 2), np.linalg.norm(f, 2))
                assert abs(2*logdet(np.eye(p)+e)-logdet(np.eye(2*p)+f)) <= (
                    4*p*eta**k/(k*(1-eta))+1e-10)
    assert asym > 0
    # Different short records can cost volume even without a winding path.
    for p in [8, 11, 20]:
        assert abs(2*logdet(np.eye(p))-logdet(2*np.eye(2*p))+2*p*math.log(2)) < 1e-11
    print("GM2: 32 period pairs,", checks, "short trace identities,",
          asym, "nonsymmetric residuals; 3 unmatched controls")


def haar_checks():
    v, w = np.polynomial.legendre.leggauss(192)
    theta = math.pi*(1+v)/2
    w = w*np.sin(theta)**2
    d = 1 - np.cos(theta)
    for t in [.002, .1, 1., 4., 16., 100., 200.]:
        h = w*np.exp(-t*d)
        h /= h.sum()
        a = t*(h @ d)
        assert 0 <= a <= 1.5
        assert abs(a - 1.5 + h @ (d/(2-d))/2) < 2e-11
        for L in [3, 5, 11, 101]:
            val = 1.5*(3*L**4+1)-4*a
            assert 4.5*(L**4-1) <= val <= 1.5*(3*L**4+1)
    print("GM4: 7 one-link quadratures, 28 derivative bounds")


def check_weights():
    # Rational adversarial endpoints of GM4. Arbitrary trial resets are not
    # claimed to be Wilson trajectories.
    count = 0
    for n in range(2, 22):
        L = [1]+[3+2*(j//5) for j in range(1, n+1)]
        B = [32]
        bhat = [F(3)]
        for j in range(1, n+1):
            B.append(B[-1]*L[j])
            bhat.append(bhat[-1]*(1+F(j % 4, 3)))
        for endpoint in [0, 1, 2]:
            a = [F(0)]
            for j in range(1, n+1):
                h = F((j+endpoint) % 3, 2)
                beta = bhat[j]*(F(1, 2)+F(3, 2)*h)
                slope = (F(3, 2)*(3*L[j]**4+1)-6*(1-h))/beta
                a.append(slope*B[j-1]**4)
            eps = [F((-1)**j*(j+1), j+5) for j in range(n+1)]
            W = [sum(a[:j]) for j in range(n+1)]
            for j in range(2, n+1):
                ref = B[j-1]**4/bhat[j-1]
                assert 2*ref <= W[j] <= 11*ref
                count += 1
            for delta_top in [F(0), F(1, 7), F(-1, 11)]:
                diff = [delta_top + sum(eps[j+1:]) for j in range(n+1)]
                v = -sum(x*y for x,y in zip(a, diff))
                assert v == -delta_top*sum(a)-sum(x*y for x,y in zip(W,eps))
                assert v <= -delta_top*sum(a)+sum(11*B[j-1]**4/bhat[j-1]*
                            max(0, -eps[j]) for j in range(2,n+1))
    print("GM5:", count, "exact weight bounds, 180 signed sums")


def cluster_checks():
    from itertools import product, combinations_with_replacement
    # Ring of iid signs. Edge interaction theta_i theta_{i+1}.
    # Local terms are independent for disjoint supports.
    def partitions(seq):
        if not seq:
            yield ()
            return
        h, rest = seq[0],seq[1:]
        for p in partitions(rest):
            yield ((h,),)+p
            for i in range(len(p)):
                yield p[:i]+((h,)+p[i],)+p[i+1:]
    def cumulant(row, table):
        # supports represented by bitmasks, product moments by XOR.
        z=0
        for p in table:
            for block in p:
                x=0
                for i in block:
                    x ^= row[i]
                if x: break
            else:
                z+=(-1)**(len(p)-1)*math.factorial(len(p)-1)
        return z
    def trees(row):
        if len(row)==1: return 1
        g=np.array([[int(i!=j and a&b!=0) for i,a in enumerate(row)]
                    for j,b in enumerate(row)])
        lap=np.diag(g.sum(axis=0))-g
        return round(np.linalg.det(lap[:-1,:-1]))
    t=.18
    for p in (4,5,7):
        def average(n):
            return math.log(sum(math.exp(t*sum(a*b for a,b in zip(x,x[1:]+x[:1])))
                               for x in product((-1,1),repeat=n))/2**n)
        d=2*average(p)-average(2*p)
        z=math.tanh(t)**p
        assert abs(d-2*math.log1p(z)+math.log1p(z*z))<1e-10 and d>0
    checks=0
    for d in range(1,6):
        table=list(partitions(tuple(range(d))))
        values=[]
        for n in (5,10):
            sites=[(1<<i)|(1<<((i+1)%n)) for i in range(n)]
            S=0
            for row in combinations_with_replacement(sites,d):
                value=cumulant(row,table)
                assert abs(value)<=2**(d-1)*trees(row)
                S+=value*math.factorial(d)//math.prod(math.factorial(row.count(z)) for z in set(row))
                checks+=1
            values.append(F(S,n*math.factorial(d)))
        if d<5: assert values[0]==values[1]
        else: assert values[0]-values[1]==F(1,5)
    print("GM6:", checks, "cumulant bounds; 3 exact ring formulas; first unmatched order 5")


if __name__=="__main__":
    matrix_checks()
    haar_checks()
    check_weights()
    cluster_checks()


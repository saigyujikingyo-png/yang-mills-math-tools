"""Exact checks for TABLE.md. Reads no files and uses only the standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod


def det2(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]


def det3(a):
    x, y, z = a
    return (x[0]*(y[1]*z[2]-y[2]*z[1]) - x[1]*(y[0]*z[2]-y[2]*z[0])
            + x[2]*(y[0]*z[1]-y[1]*z[0]))


def hankel(moment, shift):
    return [[moment(shift+i+j) for j in range(2)] for i in range(2)]


def pencil(moment, rows, columns):
    return [[moment(i+j) for j in columns] for i in rows]


def vandermonde(xs):
    return prod(y-x for x,y in combinations(xs, 2))


@lru_cache(maxsize=None)
def complete(k, u, v, w):
    return sum(u**a*v**b*w**(k-a-b) for a in range(k+1) for b in range(k-a+1))


def schur(k, xs):
    x, y, z = xs
    return complete(k, x*y, x*z, y*z)


def check_alternants():
    count = 0
    for xs in product([Q(i, 4) for i in range(5)], repeat=3):
        for n in range(1, 11):
            k = n-1
            a = [[x**i for x in xs] for i in (0,n,n+1)]
            h = schur(k, xs)
            # Multiplication also tests the polynomial identity at collided and zero nodes.
            assert det3(a) == vandermonde(xs)*h
            assert h**3 >= comb(n+1,2)**3 * prod(xs)**(2*k)
            count += 1
    return count


def atom_moments(nodes, weights):
    @lru_cache(maxsize=None)
    def moment(i):
        return sum(w*x**i for x,w in zip(nodes,weights,strict=True))
    return moment


def checks(moment, ns, atoms=None):
    h0, hm = hankel(moment,0), hankel(moment,-1)
    delta0, deltam = det2(h0), det2(hm)
    assert h0[0][0] > 0 and delta0 > 0 and deltam > 0
    tr = (h0[1][1]*hm[0][0] + h0[0][0]*hm[1][1]-2*h0[0][1]*hm[0][1])/delta0
    rho = 1/tr
    alpha, d2 = moment(1)/moment(0), moment(2)-moment(1)**2/moment(0)
    assert tr == moment(-1)/moment(0)+(alpha**2*moment(-1)-moment(1))/d2
    f1 = det3(pencil(moment,(-1,0,1),(0,1,2)))
    jm = det3(hankel_three(moment,-2))
    assert f1 > 0 and jm > 0
    if atoms is not None:
        nodes, weights = atoms
        triples = [(tuple(nodes[i] for i in ids), prod(weights[i] for i in ids))
                   for ids in combinations(range(len(nodes)), 3)]
        pairs = [(nodes[i]*nodes[j], weights[i]*weights[j]*(nodes[i]-nodes[j])**2)
                 for i,j in combinations(range(len(nodes)), 2)]
        assert jm == sum(w*vandermonde(xs)**2/prod(xs)**2 for xs,w in triples)
        assert deltam == sum(w/t for t,w in pairs)
    nrows = ndirs = 0
    for n in ns:
        hn = hankel(moment,n)
        psd = [[hn[i][j]-rho**n*h0[i][j] for j in range(2)] for i in range(2)]
        assert psd[0][0] >= 0 and psd[1][1] >= 0 and det2(psd) >= 0
        for a,b in ((1,0),(0,1),(1,-1),(-2,3),(Q(1,3),Q(-5,8))):
            def g(s):
                return a*a*moment(s)+2*a*b*moment(s+1)+b*b*moment(s+2)
            # Negative-moment Jensen, followed by the projection along the original Df.
            assert g(n)*g(-1)**n >= g(0)**(n+1)
            assert g(n)**2 >= rho**n*g(0)*g(2*n)
            ndirs += 1
        dn = det2(hn)
        assert dn*deltam**n >= delta0**(n+1)
        assert dn*det2(hankel(moment,n+2)) >= det2(hankel(moment,n+1))**2
        fn = det3(pencil(moment,(-1,0,1),(0,n,n+1)))
        residual = [[moment(i+j)-moment(i)*moment(j)/moment(0) for j in (n,n+1)]
                    for i in (-1,1)]
        assert -moment(0)*det2(residual) == fn
        if atoms is not None:
            assert dn == sum(w*t**n for t,w in pairs)
            assert fn == sum(w*vandermonde(xs)**2*schur(n-1,xs)/prod(xs) for xs,w in triples)
        # Cube both sides to test the exponent 2(n-1)/3 without real roots.
        assert fn**3 * jm**(2*(n-1)) >= comb(n+1,2)**3 * f1**(2*n+1)
        nrows += 1
    return nrows, ndirs


def hankel_three(moment, shift):
    return pencil(moment,range(3),range(shift,shift+3))


def cube_jensen(ns):
    # Cube nodes give a second, unsquared check of each separate Jensen/AM–GM step.
    roots = [Q(i,5) for i in range(1,5)]
    nodes, weights = [x**3 for x in roots], [Q(2),Q(3),Q(5),Q(7)]
    moment = atom_moments(nodes,weights)
    triplets = []
    for ids in combinations(range(4),3):
        xs = tuple(nodes[i] for i in ids)
        weight = prod(weights[i] for i in ids)*vandermonde(xs)**2/prod(xs)
        triplets.append((prod(roots[i] for i in ids), weight))
    f1 = sum(w for _,w in triplets)
    jm = sum(w/r**3 for r,w in triplets)
    for n in ns:
        k = n-1
        lower = sum(w*r**(2*k) for r,w in triplets)
        fn = det3(pencil(moment,(-1,0,1),(0,n,n+1)))
        assert fn >= comb(n+1,2)*lower
        assert lower**3*jm**(2*k) >= f1**(2*k+3)
    return len(ns)


def endpoint_controls(ns):
    # Absolutely continuous dμ=(5/2)x^(3/2)dx on [0,1], dν=(1-x²)dμ.
    # Both endpoints are nonatomic, sup supp μ=1, and ∫x^(-5/2)dμ=∞ but ν_-2=4.
    def continuous(i):
        assert i >= -2
        return Q(20,(2*i+5)*(2*i+9))
    assert continuous(-2)==4
    rows, directions = checks(continuous, ns)
    # A two-point law can pass every second-order shift while every F_n vanishes.
    two = atom_moments((Q(1,4),Q(3,4)),(Q(2),Q(5)))
    for n in ns:
        assert det2(hankel(two,n))>0 and det3(pencil(two,(-1,0,1),(0,n,n+1)))==0
    return rows, directions, len(ns)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ns = range(1,13)
    rows = directions = 0
    laws = [
        ((Q(1,4),Q(1,2),Q(3,4)), (Q(1,3),Q(2,7),Q(5,9))),
        ((Q(1,8),Q(1,3),Q(5,8),Q(7,8)), (Q(2),Q(5),Q(7),Q(11))),
        ((Q(1,125),Q(8,125),Q(27,125),Q(64,125)), (Q(2),Q(3),Q(5),Q(7))),
    ]
    for nodes, weights in laws:
        r,d = checks(atom_moments(nodes,weights),ns,(nodes,weights))
        rows += r
        directions += d
    r,d,two_point = endpoint_controls(ns)
    print(f"alternants {check_alternants()}, joint Hankel/three-particle rows {rows+r}, "
          f"negative-moment Jensen directions {directions+d}, cubic-node Jensen splits {cube_jensen(ns)}, "
          f"nonatomic rows {r} (included), two-point rank failures {two_point}")

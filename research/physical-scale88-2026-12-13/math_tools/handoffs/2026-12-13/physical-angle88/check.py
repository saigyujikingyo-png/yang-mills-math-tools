"""Finite exact checks for physical-angle88.  Standard library, no file writes."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, lcm
from collections import defaultdict


def check_lattices():
    checked = 0
    for p in range(-12, 13):
        for q in range(1, 21):
            if gcd(p, q) != 1:
                continue
            a = pow(p, -1, q) if q != 1 else 0
            b = (1 - a * p) // q
            assert a * p + b * q == 1
            for x, t in product((F(2, 3), F(7, 4), F(19)), (F(4, 5), F(2), F(8))):
                shift = p * x / q - t
                u, v = t + shift, shift - t
                U = a * u + b * x
                V = -q * v + p * x
                assert U == x / q and V == 2 * q * t
                assert -q * u + p * x == 0 and U * V == 2 * x * t
                assert (a * v + b * x) / V == U / V - F(a, q)
                checked += 1
    for x, t in product(map(F, range(1, 9)), map(F, range(1, 9))):
        # (t,x/2),(0,x) -> (2t,0),(t,x/2)
        assert 2 * x / 2 - x == 0
        assert t * x == (2 * t) * (x / 2)
    return checked


def check_stencil():
    for k in range(1, 15):
        d = defaultdict(int)
        # tau_(0,-k) Delta_((0,1))^(2k) via e_+ and -e_0.
        for j in range(2 * k + 1):
            for r in range(j + 1):
                for s in range(2 * k - j + 1):
                    c = comb(2*k, j)*comb(j, r)*comb(2*k-j, s)*(-1)**(2*k-r-s)
                    d[r-j-s, r-k] += c
                    assert abs(r-j-s) + abs(r-k) <= 4*k
        assert {key: value for key, value in d.items() if value} == {
            (0, r-k): comb(2*k, r)*(-1)**r for r in range(2*k+1)
        }
    # pi < 22/7.  The base of the geometric decay in LOCAL (L6).
    assert F(9*16*32*22, 65536*7) < F(1, 2)
    assert F(22, 65536*7) < F(1, 128)


def evaluate(p, x):
    result = 0
    for c in reversed(p):
        result = c + result*x
    return result


def multiply_root(p, z):
    return [a-b*z for a, b in zip([0]+p, p+[0])]


def hermite_negative_power(nodes, n):
    """Confluent Newton interpolation in exact arithmetic, repeated nodes."""
    nodes = sorted(nodes * 2)
    p = [F(0)] * len(nodes)
    column = [x**(-n) for x in nodes]
    factors = [F(1)]
    for j in range(len(nodes)):
        if j:
            column = [
                (-1)**j * comb(n+j-1, j) * nodes[i]**(-n-j)
                if nodes[i] == nodes[i+j]
                else (column[i+1]-column[i]) / (nodes[i+j]-nodes[i])
                for i in range(len(nodes)-j)
            ]
            factors = multiply_root(factors, nodes[j-1])
        assert column[0]*(-1)**j > 0
        for i, f in enumerate(factors):
            p[i] += column[0]*f
    return p


def check_hermite():
    cases = [
        [F(1, 2), F(1, 2)],
        [F(1), F(3, 5), F(3, 5), F(1, 2)],
        [F(999, 1000), F(999001, 1000000), F(1, 2), F(1)],
        [F(1)] * 5,
    ]
    count = 0
    for nodes in cases:
        h = len(nodes)
        for n in (2*h, 5*h+1, 17*h):
            poly = hermite_negative_power(nodes, n)
            assert sum(map(abs, poly)) <= min(nodes)**(-n) * F(32*n, h)**(2*h)
            for x in set(nodes):
                deriv = list(poly)
                for j in range(2*nodes.count(x)):
                    target = (-1)**j * comb(n+j-1, j) * x**(-n-j)
                    assert evaluate(deriv, x) == target
                    deriv = [v * F(i, j+1) for i,v in enumerate(deriv) if i]
            for x in (F(i, 72) for i in range(73)):
                value = evaluate(poly, x)
                assert x**n * value <= 1
                if x <= min(nodes):
                    assert value >= min(nodes)**(-n)
                count += 1
    # Wrong extrapolation: a minorant need not be positive above its largest node.
    p = hermite_negative_power([F(1, 2)], 8)
    assert evaluate(p, F(1)) == -7*256
    return count


def check_scale():
    for j in range(80):
        old = 16*2**j + 6*j + 96
        new = 16*2**(j+1) + 6*(j+1) + 96
        assert 2*old - 3*(31+2*j) == new - 3
        assert 2*old - 3*(29+2*j) == new + 3
        assert 2*old <= 224*2**j
    assert 14*8**3*40961 < 2**29 * F(2, 3)  # log(2)>2/3
    assert 4096 - 150*(1+14*F(7, 10)) > 2048  # log(2)<7/10
    # Independent exponent bookkeeping for VARIABLE. r^2 = 2^p.
    assert 64*(2+330*F(9, 4)*F(21, 20)**2) < 65536
    assert F(3)*32767/(256*F(21,20)**2) > 300
    assert F(7,20)*1024 > 240 + 2
    assert (127-15)**2 * 2 > 157**2
    assert 16**2 < 8**3
    assert F(9,4)**3 < 32**2
    assert F(14,1024) < F(1,21)  # log(21/20)>1/21
    count = 0
    for d in range(41):
        n = 2**d
        for j in range(d+2):
            b = 2**j
            r2 = 2**(d+2-j)
            assert b*r2 == 4*n
            assert (32*n*b*b)**2*r2 <= (512*n**3)**2
            # m/(128*t_j*b) >= 1024*h*r, after cancelling h and squaring out r.
            assert 2**19*n*n == 128*1024*n*b*r2
            assert (4*b)**3 <= 512*n**3
            assert h_bound(n) == 512
            count += 1
    return count


def h_bound(n):
    """At the terminal box u=2V/m, return the reciprocal of u*h/n."""
    return F(2**19 * n**3, 2*512*n**3)


def check_skew_orders():
    """The time subgroup and quotient lengths in RESIDUES, including composite q."""
    cases = nonmaximal = 0
    for q in range(2, 20):
        for vec in product(range(q), repeat=3):
            angles = tuple(F(a,q) for a in vec)
            orders = tuple(a.denominator for a in angles)
            if lcm(*orders) != q:
                continue
            nonmaximal += max(orders) < q
            prefix = 1
            volume = F(1)
            for j, angle in enumerate(angles):
                scaled = prefix*angle
                d = scaled.denominator
                if d > 1:
                    inv = pow(scaled.numerator,-1,d)
                    shift = inv*scaled
                    assert (shift-F(1,d)).denominator == 1
                    # d times the residual shift belongs to the new skew lattice.
                    assert d*inv*prefix == inv*(prefix*d)
                    # A common mesh also accommodates the (k+1)! root.
                    for k in (1,2,5):
                        mesh = q*factorial(k+1)
                        for theta in angles[j+1:]:
                            assert (inv*prefix*theta*mesh/factorial(k+1)).denominator == 1
                prefix *= d
                assert prefix == lcm(*orders[:j+1])
                volume /= d
                assert volume*prefix == 1
            assert prefix == q
            cases += 1
    assert nonmaximal > 0
    return cases, nonmaximal


def check_near_one():
    """T2, M3, R3 and the two-root countercheck, in exact arithmetic."""
    cases = 0
    for k in range(1,6):
        for r in (101,1009,10007):
            delta = F(1,r)
            a = [1-delta*F(i,k) for i in range(k)]
            mean = sum(a)/k
            variance = lambda v: sum((x-y)**2 for x,y in product(v,repeat=2))/(2*k*k)
            assert variance([v**16 for v in a]) >= 4*variance(a)
            assert (1-a[-1])**2 <= k*k*variance(a)
            assert F(1,k)*sum((v-mean)**2 for v in a) == variance(a)
            for sign in (-1,1):
                w = [1+sign*(v-mean) for v in a]
                epsilon = max(sum(x*x for x in w)-k,k-sum(w))
                assert sum((x-1)**2 for x in w) <= 3*epsilon
                for p in range(1,17):
                    taylor = p*(p-1)*F(3,2)**max(0,p-2)/2
                    assert abs(sum(x**p for x in w)-k) <= (p+3*taylor)*epsilon
                ws = w+[delta**2,delta**3]
                eta = max(abs(sum(x**j for x in ws)-k) for j in (1,2,3))
                assert sum(x*(x-1)**2 for x in ws) <= 4*eta
                assert sum(x for x in ws if x < F(1,2)) <= 16*eta
                assert sum((x-1)**2 for x in ws if x >= F(1,2)) <= 8*eta
                for n in range(2,13):
                    assert sum(x**n for x in ws if x < F(1,2)) <= (16*eta)**n
                cases += 1
            x,y = (F(1),1-2*delta),(1-delta,1-delta)
            assert sum(x)==sum(y) and x[0]-y[0]==delta
            assert sum(t*t for t in x)-sum(t*t for t in y)==2*delta**2
    return cases


def mm(a,b):
    columns = list(zip(*b))
    return [[sum(i*j for i,j in zip(row,col)) for col in columns] for row in a]


def trace_power(a,n):
    if n == 1:
        return sum(row[i] for i,row in enumerate(a))
    b = a
    for _ in range(n-1):
        b = mm(b,a)
    return sum(row[i] for i,row in enumerate(b))


def bond(x,y):
    return 4 if x == y else 1


def half_bond(x,y):
    return 2 if x == y else 1


def spin_transfer(length):
    spins = list(product((0,1), repeat=length))
    def element(a,b):
        z = 1
        for i in range(length):
            z *= half_bond(a[i-1],a[i])*half_bond(b[i-1],b[i])*bond(a[i],b[i])
        return z
    return [[element(a,b) for b in spins] for a in spins]


def check_double_reflection(cases):
    """12x12 example. Contract the reflected torus along v, four spins per column."""
    n, band = 12, 4
    width = 2*band
    even = [dict(zip(range(0,width,2),s)) for s in product((0,1),repeat=band)]
    odd = [dict(zip(range(1,width,2),s)) for s in product((0,1),repeat=band)]
    def between(a,b):
        z = 1
        for u,s in a.items():
            z *= bond(s,b[(u-1)%width])*bond(s,b[(u+1)%width])
        return z
    transfer = [[between(a,b) for b in even] for a in odd]
    pair = mm(transfer,list(zip(*transfer)))
    outside = pair
    for _ in range(n-2):
        outside = mm(outside,pair)
    cap = trace_power(spin_transfer(band),2*n)
    result = []
    for matrix,den in cases:
        square = 0
        for i,a in enumerate(odd):
            for j,b in enumerate(odd):
                # a,b live at v=-1,+1. The two cuts at u=2,6 are mirror images.
                w = outside[j][i]
                for u in (0,4):
                    w *= sum(bond(s,a[(u-1)%width])*bond(s,a[u+1])
                             *bond(s,b[(u-1)%width])*bond(s,b[u+1]) for s in (0,1))
                for u,sign in ((2,1),(6,-1)):
                    w *= sum(
                        matrix[2*s+t]*bond(s,b[u-sign])*bond(t,a[u+sign])
                        *half_bond(s,a[u-sign])*half_bond(t,a[u-sign])
                        *half_bond(s,b[u+sign])*half_bond(t,b[u+sign])
                        for s,t in product((0,1),repeat=2))
                square += w
        assert 0 <= square <= den**2*cap
        result.append(F(square,den**2*cap))
    assert 0 < result[3] < result[0] < 1
    assert result[0]*cap == trace_power(pair,n)
    return result[3]


def check_defect():
    """Test OPERATOR with a Z/2 single spectator Polyakov spin on a 6x6x1 lattice.

    The ordinary Z/2 Wilson action at transverse length one factors exactly
    into the two-dimensional gauge model and a ferromagnetic spin model.
    Only the spin factor is needed here. No continuum approximation.
    """
    n = 6
    spins = list(product((0,1), repeat=n))
    cap = trace_power(spin_transfer(2),12)
    cases = [
        ((1,0,0,1),1), ((1,0,0,-1),1), ((0,1,1,0),1),
        ((0,1,-1,0),1), ((3,-4,4,3),5), ((5,12,12,-5),13),
        ((1,0,0,0),1), ((0,1,0,0),1),
    ]
    squares = [0]*len(cases)
    for a in spins:
        for b in spins:
            other = 1
            for i in range(1,n):
                other *= sum(bond(a[i],s)*bond(a[i-1],s)
                           * bond(b[i],s)*bond(b[(i+1)%n],s) for s in (0,1))
            # One defect on u=1, horizontal cut.  The x bonds have half weight
            # on the two faces. The t bonds use just one of the two variables.
            weights = [
                bond(a[0],s)*bond(b[0],t)
                *half_bond(a[-1],s)*half_bond(a[-1],t)
                *half_bond(b[1],s)*half_bond(b[1],t)
                for s,t in product((0,1),repeat=2)
            ]
            for index,(matrix,den) in enumerate(cases):
                kernel = other * sum(w*v for w,v in zip(weights,matrix))
                squares[index] += kernel**2
    for square,(matrix,den) in zip(squares,cases):
        assert square <= den**2*cap
    assert 0 < squares[3] < squares[0] <= cap
    ordinary = spin_transfer(n)
    half = mm(mm(ordinary,ordinary),ordinary)
    partition = sum(v*v for row in half for v in row)
    assert partition > 0
    # For S=|0><1| on one site evaluate Tr(T^3 S T^3 S_h^*) exactly.
    corr = []
    for shift in range(n):
        mask1, mask2 = 1, 1<<shift
        corr.append(sum(half[i][j]*half[i+mask1][j+mask2]
                        for i in range(64) if not (i & mask1)
                        for j in range(64) if not (j & mask2)))
    assert corr[0] <= partition and corr[1:] == corr[-1:0:-1]
    twice_cos = (2,1,-1,-2,-1,1)
    powers = [sum(c*twice_cos[(j*k)%n] for j,c in enumerate(corr)) for k in range(n)]
    assert all(p>=0 for p in powers) and sum(powers)==2*n*corr[0]
    assert powers[n//2] > 0
    return len(cases),F(squares[3],cap),F(powers[n//2],2*n*partition),check_double_reflection(cases)


def check_volume():
    """V3-V6. Exact polynomial coefficients and affine interpolation directions."""
    for n in range(4,45):
        for alpha in (F(1,4),F(2,5),F(13,20),F(4,5)):
            start = -(-n*alpha.numerator//alpha.denominator)
            coeff = [0]*(n+1)
            for j in range(start,n+1):
                for m in range(n-j+1):
                    coeff[j+m] += comb(n,j)*comb(n-j,m)*(-1)**m
            assert all(c==0 for c in coeff[:start])
            assert sum(map(abs,coeff))<=3**n
            for v in (F(0),F(1,2),F(99,100),F(1)):
                value = evaluate(coeff,v)
                assert 0 <= value <= 1
                assert value == sum(comb(n,j)*v**j*(1-v)**(n-j) for j in range(start,n+1))
    for t in (3,7,10):
        r,x,y,u = t**3,t**4,2*t**4,t**8
        for a,b in ((F(1),F(0)),(F(0),F(1)),(F(1),F(-1,u)),(F(-r),F(1))):
            w = lambda v: a*v+b*v*v
            assert w(r)>=0 and w(u)>=0
            assert w(y)/y >= F(u-y,u-x)*w(x)/x
            assert w(y)/(y*y) <= F(x*(y-r),y*(x-r))*w(x)/(x*x)


def main():
    check_volume()
    print("rational lattice basis checks", check_lattices())
    check_stencil()
    print("exact central differences through order 28 passed")
    print("Hermite grid checks",check_hermite())
    print("variable-time scale checks",check_scale())
    print("skew orders, including no maximal coordinate",check_skew_orders())
    print("near-one rational moment checks",check_near_one())
    cases, ratio, nyquist, aligned = check_defect()
    print("Z2 spin factor, local contraction tests", cases)
    print("antisymmetric squared norm / ordinary cap",ratio)
    print("Nyquist spectral weight for |0><1|",nyquist)
    print("12x12 reflected band, antisymmetric squared norm / ordinary cap",aligned)


if __name__ == "__main__":
    main()

"""Offline exact checks for the single-circle bounds. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as rep
from math import comb, prod
from pathlib import Path
import re


def add(*weighted_values):
    out = Counter()
    for factor, values in weighted_values:
        for key, x in values.items():
            out[key] += F(factor) * x
    return {k: x for k, x in out.items() if x}


def shapes():
    # All linear equalities checked coefficient by coefficient over Q.
    p, p1, d, d1, s, z = ({key: 1} for key in "pPdDsz")
    hs = [F(16), F(33, 2), F(97, 4), F(32), F(150), F(10**12)]
    for h in hs:
        a = F(15, h-1)
        alpha = add((1-a, p), (a, d), (-1, p1))
        beta = add((1, z), (-(2*h-1)/(h-1), d), (h/(h-1), p))
        gamma = add((F(14,15), s), (F(1,15), d1), (-1, z))
        q = add((h/(h-1),p), (-1/(h-1),d))
        q1 = add((h/(h-1),p1), (-1/(h-1),d1))
        qbase = add((F(16,15),p), (F(-1,15),p1))
        assert not add((15,qbase),(-15,q),(-1,alpha))
        price = add((14/(h-1),s),(-14/(h-1),d))
        assert not add((1,price),(1,q),(-1,q1),
                       (-h/(h-1),alpha),(-a,beta),(-a,gamma))
        for h2 in [h, 3*h/2, 2*h]:
            loss = 14*(h2-h)*(h-1)/(15*h*(h2-1))
            assert 0 <= loss < F(7,15)
            # Secant-slope increment on the chord [h,2h].
            dh2 = add(((2*h-h2)/h,d),((h2-h)/h,z))
            assert not add((1/(h2-1), dh2), (-1/(h2-1),p),
                           (-1/(h-1),d),(1/(h-1),p),
                           (-(h2-h)/(h*(h2-1)), beta))
    assert F(15,8)/15 == F(1,8)
    assert F(4,15)*F(7,15)==F(28,225)
    print("shapes: exact increments (2), secants (4), loss <7/15, 6 half-lengths")


def sigma(x, j):
    return sum(prod(c) for c in combinations(x, j))


def dual(x):
    # Exact order statistic, no floating-point logarithms.
    v = sorted(x)[2]
    m = 0
    while v >= F(2)**(m+1):
        m += 1
    while v < F(2)**m:
        m -= 1
    z = [t/F(2)**m for t in x]
    return m+1+sum(F((-1)**(j+1),2**j-1)*sigma(z,j) for j in range(1,5))


def extremal():
    for j in range(1,5):
        correction = F((-1)**(j+1)*2**j, 2**j-1)
        assert (2**j-1)*correction == -(-2)**j
        assert (-1)**j+correction == F((-1)**(j+1),2**j-1)
    for h in [F(16), F(49,3), F(127,4), F(32), F(64), F(10**6)]:
        assert dual((1,4,8,2*h))-dual((2,4,8,h)) == (h-1)/14
    knots = [F(2)**j for j in range(-1,7)]
    grid = sorted(knots + [F(3,4),F(5,2),F(13),F(137,4)])
    ns = 0
    for triple in rep(grid,3):
        z = [dual(triple+(t,)) for t in grid]
        # All breakpoints are in the list. Check signed jumps exactly.
        slopes = [(y-x)/(b-a) for x,y,a,b in zip(z,z[1:],grid,grid[1:])]
        for left,right,t in zip(slopes,slopes[1:],grid[1:]):
            expected = F(0)
            if t in knots and sum(v>t for v in triple)==1:
                expected = prod(v/t-1 for v in triple)/t
            assert right-left == expected >= 0
            ns += 1
        assert dual(tuple(2*t for t in triple)+(2,)) == 1+dual(triple+(1,))
    print("dual: (8)-(11),",ns,"exact signed slope jumps including non-dyadic samples")


def pressure():
    a, t, b, bm, r, rm, rmm, d = ({key: 1} for key in "atbBrRqd")
    x = add((1,t),(-4,a),(3,b))
    y = add((1,t),(-64,bm),(3,r))
    z = add((1,t),(-256,rmm))
    J = add((49152,bm),(2304,rmm),(2304,rm))
    J1 = add((49152,b),(2304,rm),(2304,r))
    L = add((16384,x),(768,y),(9,z))
    assert L == add((17161,t),(-65536,a),(1,J1),(-1,J))
    assert 49152//16 == 3072 and 2304//16 == 144 and 2304//256 == 9
    assert 3072+144+9 == 3225 and 15*3225 == 48375
    qdiff = add((15,a),(-1,d),(-F(1,3225),J1),(F(1,3225),J))
    k = F(17161,3225)
    assert qdiff == add((k,t),(-k,a),(-F(1,3225),L),(-1,d))
    qdiff2 = add((15,a),(-1,d),(-F(15,65536),J1),(F(15,65536),J))
    assert qdiff2 == add((F(15*17161,65536),t),(-F(15,65536),L),(-1,d))
    assert F(15*3225,65536)<1
    assert 3*(1-F(1,4)-F(1,16)) == F(33,16)
    assert 16*(1-F(1,4)-F(1,16)-F(1,64)) == F(43,4)
    assert F(2,27)-2*(F(8,9)+F(16,3)+32)*F(16,33)*F(1,1000) > F(1,100)
    # Positive rational kernels represented by their eigenvalue weights.
    weights = [F(1),F(1,3),F(1,7),F(1,7)]
    weights1 = [F(1),F(1,2),F(1,5),F(1,5)]
    s, s1 = sum(weights), sum(weights1)
    norm2, norm21 = 1/s,1/s1
    trace32 = sum((w/s)**16 for w in weights)
    assert norm2**16/(norm21*trace32) == s1/sum(w**16 for w in weights)
    assert norm2/sum((w/s)**2 for w in weights) == s/sum(w*w for w in weights)
    for m in [2,16,63]:
        moment = sum((w/s)**m for w in weights)
        assert moment/norm2**m == sum(w**m for w in weights)
    print("pressure: (14)-(17), 3 reweightings, (34), kappa =", k, "kappa/3 =",k/3)


def coupling():
    # Exponents are powers of z=exp(-x). All polynomials multiplied by 15.
    f, g = {1:14,2:-15,16:1},{1:16,16:-31,32:15}
    phi = {4:30,8:-15,16:30,32:-15}
    for row in (f,g):
        assert sum(row.values())==sum(j*c for j,c in row.items())==0
        assert sum(j*j*c for j,c in row.items()) > 0
    phi14 = {j//4:c for j,c in phi.items()}
    assert not add((1,f),(1,g),(1,phi),(-1,phi14))
    deriv = {j-1:j*c for j,c in add((1,phi),(1,f)).items()}
    trans = [sum(c*comb(31-j,k-j) for j,c in deriv.items() if j<=k)
             for k in range(32)]
    assert trans[-1]==0 and min(trans[:-1])==14
    assert sum(deriv.values())==0
    assert sum(phi.values())==30
    # Exact equality on the limiting path. Each of four steps pays its full cost.
    initial_z = F(1,2)**(4**4)
    def value(poly,z):
        return sum(c*z**j for j,c in poly.items())
    cost = sum(value(add((1,f),(1,g)),F(1,2)**(4**j)) for j in range(1,5))
    assert cost == value(phi,F(1,2))-value(phi,initial_z)
    # beta comes two scales later; the correction cancels it, leaving current beta.
    be,be1,be2,ga = ({k:1} for k in "bcdg")
    diff = add((1,be1),(1,be2),(-1,be),(-1,be1))
    assert add((1,be2),(1,ga),(-1,diff)) == add((1,be),(1,ga))
    assert F(14,15)/3 == F(14,45)
    assert prod((8,16,32)) == 4*prod((4,8,32))
    assert prod((8,16,64)) == 2*prod((8,16,32))
    print("original: aligned geometry, (27)-(28), derivative coefficients", *trans)
    print("original: (33) beta shift cancels, limiting exponent",F(45,14))


def power_three():
    two = F(2)
    small = lambda k: two**(-k)
    D, tau, xi, displacement = [small(k) for k in (300,56,54,90)]
    # Exp series through fourth order plus a geometric tail, with first ratio 1/6.
    e_max = 1+1+F(1,2)+F(1,6)+F(1,24)+F(1,120)*F(6,5)
    assert e_max < F(11,4) and e_max**2<8
    assert e_max+e_max/(1-F(2,5))<8  # e>5/2
    assert F(15*16,47)<6 and 6*128*F(1,1536)==F(1,2)
    assert 32*small(61)==tau
    assert tau*2**12*2**244*6*D/1024 < small(100)
    assert 48*small(100) < displacement
    assert 4*(2+tau)**2 < 20 and (2+tau)**2 < 4*(1+xi)
    assert 2*(2+tau)<4+xi
    assert 207*D+639*D+32*displacement < small(84)
    assert (1+F(1,15))*small(84)+(1+2*6+32*96)*D < small(82)
    assert small(82)+207*D < small(81)
    eta = F(1,128)
    A = 2-(4*eta)**2-(16*eta)**2-4*small(8)
    assert A==F(2015,1024)
    assert eta/(1+xi)-displacement > eta/2
    assert (4+xi)*(2+displacement)<12 and (1+xi)*(12+displacement)<16
    assert 16*xi+displacement<small(49)
    assert 12*xi/16+displacement<small(53)
    assert 44*small(49)+40*small(53)<small(42)
    assert F(14,15)*F(1,3)*(eta/2)**2 >= small(27)
    assert F(14,15)*small(24)*F(1,4)>=small(27)
    assert 3+(1+9)/(eta/2) <= 2**12 and small(82)+2**13*D<small(80)
    assert 33*small(84)<small(78)
    assert small(81)+17*small(84) < small(79)
    assert (1-small(78))*(1-small(79))>1-small(76)
    assert 72*small(84)<small(48)*small(27)
    assert (1+small(15))/prod(1-small(k) for k in [76,48,80])<1+small(7)
    theta, sigma = F(9,10),F(19,20)
    assert 2*theta*(1+small(7))<sigma*A
    assert F(14,15)/(1+2*theta)==F(1,3)
    print("power three: recursion (35) and all strict margins in (37) checked")


def documents():
    root = Path(__file__).resolve().parent
    files = list(root.glob("*.md"))
    tags = []
    for p in files:
        content = p.read_text(encoding="utf8")
        for a,b in ((r"\(",r"\)"),(r"\[",r"\]"),("{","}")):
            def count_delimiter(token):
                return len(re.findall(r"(?<!\\)"+re.escape(token),content))
            assert count_delimiter(a)==count_delimiter(b),(p,a)
        for link in re.findall(r"\]\(([^)]+)\)",content):
            assert (root / link).is_file(),link
        tags.extend(map(int,re.findall(r"\\tag\{(\d+)\}",content)))
    assert sorted(tags)==list(range(1,38)),sorted(tags)
    print("local references and all 37 display tags checked")


if __name__ == "__main__":
    shapes()
    extremal()
    pressure()
    coupling()
    power_three()
    documents()

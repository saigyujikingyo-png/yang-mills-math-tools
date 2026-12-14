"""Exact certificate for the two-box criterion, offline Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as rep
from sys import argv

# abcj means C_(a,b,c),j. In the pressure columns 7 encodes infinity.
RATES = """
0000 0010 0110 0111 0121 0122 0220 1110 1121 1122
1130 1221 1222 1232 1233 1330 1331 1332 1342 1343
1344 2232 2332 2344 2350 2351 2352 2353 2441 2442
2443 2453 3332 3333 3443 3552 3553 3554 3564 4663 4664
""".split()
PRESSURE = """
P0013 C0020 C0120 P0124 C0131 P0133 S0133 P0143 S0170 P0173
C0221 C0222 C0232 C0233 P0235 C0241 P0253 S0271 P0275 S1112
C1120 C1131 S1170 P1174 C1231 C1242 P1346 C1442 C1443 C1444
P1463 S1463 S1464 S1465 S1470 P1473 P1664 C2221 C2222 S2223
C2231 S2234 C2240 C2242 S2270 S2271 P2273 C2331 C2342 C2344
P2355 S2370 S2371 P2375 P2455 S2455 P2465 S2465 P2553 C2553
S2554 C2554 C2564 S2664 S3445 C3452 C3453 S3455 P3466 S3471
S3472 S3473 S3474 P3476 C3554 C3564 P3664 S3664 S3665 P4666
P4676 P4776 P5566 C5663 C5664 P5675 P6663 C6663 C6664 S6665
S6671 S6775 S7774 S7775 R0130 R1240 R1241 R2350 R2351 R2352
R2353 R3461 R3462 R3463 R3464
""".split()
# A second zero identity, stated with the five missing curvatures included below.
BRIDGE = """
0111 8/21   0121 4/7    0122 6/7      0131 -2/3
1110 -8/21  1111 -4/7   1121 -2/3     1122 -25/63
1130 10/21  1221 -38/63 1222 787/945  1232 646/315
1233 506/945 1240 -3/7  1241 -4/9     1330 1/3
1332 118/135 1333 14/45 1343 4/135    1344 2/45
1352 14/135 2221 -1642/945 2222 -821/315 2232 -208/135
2233 -253/315 2241 -821/945 2332 -32/63 2333 -2/21
2344 -7/135 2351 -13/35 2352 -7/45 3332 1/3
3342 1/9 3442 7/135 3443 1/45 3444 1/135 3461 -1/45 3462 -1/135
""".split()
INF = 7
ZERO = (0,)*4
TARGET = (2,3,5)


def shift(a, h):
    return tuple(i+h for i in a)


def put(v, key, x):
    value = v.get(key, 0) + x
    if value:
        v[key] = value
    else:
        v.pop(key, None)


def plus(v, w, factor=1):
    for key, x in w.items():
        put(v, key, factor*x)


def parse(code):
    a, b, c, j = map(int, code)
    assert 0 <= a <= b <= c <= INF and 0 <= j < INF
    return (a,b,c), j


def rate(code):
    a,j = parse(code)
    return shift(a, -j)


def row(code):
    """One column on the 329 unordered multiplier quadruples."""
    k = code[0]
    a, j = parse(code[1:])
    if k == 'P':
        terms = ((j,1),(INF,-2**j))
    elif k == 'S':
        assert j < 6
        r = F(1,2) if INF in a else F(1)
        terms = ((j,r),(j+1,-1),(INF,2**(j+1)-r*2**j))
    else:
        assert k in 'CR' and j <= 4 and INF not in a
        if k == 'R':
            assert shift(a,2-a[0]) == TARGET
            assert 0 <= j+2-a[0] <= 3
        sign = 1 if k == 'C' else -1
        terms = tuple((j+i,sign*c) for i,c in enumerate((2,-3,1)))
    v = {}
    for t,x in terms:
        key = tuple(sorted(a+(t,)))
        if key != (INF,)*4:
            put(v,key,F(x))
    return v


def antiderivative(v):
    """Compute candidate Q by accumulating coefficients along diagonal orbits."""
    u = {}
    for key,x in v.items():
        for h in range(7-key[-1]):
            put(u,shift(key,h),x)
    return u


def solve(columns, rhs):
    """Full-column-rank sparse elimination over Q. Verify all rows afterwards."""
    m = len(columns)
    equations = {}
    for j, col in enumerate(columns+[rhs]):
        for t,x in col.items():
            if x:
                equations.setdefault(t,{})[j] = F(x)
    initial = list(equations.values())
    pivots = {}
    for eq in initial:
        while eq:
            j = min(eq)
            assert j < m, "inconsistent equations"
            if j not in pivots:
                pivots[j] = {k:x/eq[j] for k,x in eq.items()}
                break
            plus(eq,pivots[j],-eq[j])
    assert len(pivots) == m
    sol = [F(0)]*m
    for i in reversed(range(m)):
        r = pivots[i]
        sol[i] = r.get(m,F(0)) - sum(x*sol[j] for j,x in r.items() if i<j<m)
    check = {}
    for col,x in zip(columns,sol):
        plus(check,col,x)
    assert check == rhs
    return sol


def primary():
    # Sum r C = Q - shift Q. Accumulation vanishes at all top keys.
    # Q(1)=1 and Q - F_0/1000 = sum w (P,S,C,R).
    cols = []
    assert len(set(RATES)) == len(RATES) == 41
    assert len(set(PRESSURE)) == len(PRESSURE) == 105
    for code in RATES:
        v = antiderivative(row('C'+code))
        col = {('top',k):x for k,x in v.items() if k[-1]==6}
        col['unit'] = sum(v.values())
        plus(col,v)
        cols.append(col)
    for code in PRESSURE:
        col = {}
        plus(col,row(code),-1)
        cols.append(col)
    sol = solve(cols,{'unit':F(1),ZERO:F(1,1000)})
    r = dict(zip(RATES,sol))
    w = dict(zip(PRESSURE,sol[len(r):]))
    assert min(w.values()) > 0
    assert [k for k,x in r.items() if x < 0] == ['235'+str(j) for j in range(4)]
    assert all(r.values())
    a = [-r['235'+str(j)] for j in range(4)]
    assert a == [F(1,45),F(43,35),F(29,15),F(8,3)]
    # Independent reconstruction using the pressure side first.
    Q = {ZERO:F(1,1000)}
    for key,x in w.items():
        plus(Q,row(key),x)
    assert max(k[-1] for k in Q) <= 5 and sum(Q.values()) == 1
    assert sum(2**sum(k)*x for k,x in Q.items()) == 0
    for d in range(1,5):
        # Symmetric multiaffine modes of degree d all vanish.
        def elementary(k):
            poly = [1]
            for x in k:
                poly = [a+(2**x)*b for a,b in zip(poly+[0],[0]+poly)]
            return poly[d]
        assert sum(elementary(k)*x for k,x in Q.items()) == 0
    diff = Q.copy()
    for key,x in Q.items():
        put(diff,shift(key,1),-x)
    for key,x in r.items():
        plus(diff,row('C'+key),-x)
    assert not diff
    print('rank',len(sol),'pressure',dict(Counter(k[0] for k in w)),
          'positive rates',len(r)-4,'Q terms',len(Q))
    print('source',*(str(x) for x in a))
    if '--full' in argv:
        for name,table in [('r',r),('w',w),('Q',Q)]:
            for k,v in sorted(table.items()):
                print(name,k,v)
    return r,Q,a


def complete(r,Q):
    known = {rate(k) for k in r}
    missing = set(rep(range(3),3))-known
    assert missing == {(0,0,2),(0,1,2),(1,1,2),(1,2,2),(2,2,2)}
    v = {}
    for k,x in zip(BRIDGE[::2],BRIDGE[1::2]):
        if F(x)<0:
            assert rate(k) in known
        plus(v,row('C'+k),F(x))
    for a in missing:
        k = ''.join(map(str,shift(a,1)))+'1'
        plus(v,row('C'+k))
    assert not v
    # Width-two grids are already controlled. Reconstruct all Q nodes.
    good = {k for k in rep(range(11),4) if k[-1]-k[0]<=2}
    need = {shift(k,2) for k in Q}
    depth = 0
    while not need <= good:
        more = set()
        for a in known:
            for j in range(9):
                s = shift(a,j)
                if s[0]<0 or s[-1]>10:
                    continue
                triple = {tuple(sorted(s+(j+i,))) for i in range(3)}
                if len(triple-good)==1:
                    more |= triple
        assert more-good, sorted(need-good)
        good |= more
        depth += 1
    print('rate classes',len(known),'recovered',len(missing),
          'identity terms',len(BRIDGE)//2+len(missing),'closure depth',depth)


def endpoints(a):
    # Compare the two Green kernels at every knot. Also reverse the estimate.
    def hinge(t,b):
        return max(F(0),F(t)-b)
    ratios = []
    for b in sorted([F(2**i) for i in range(6)]+[F(33,2)]):
        z = [hinge(2**i,b) for i in range(6)]
        A = sum(x*(2*z[j]-3*z[j+1]+z[j+2]) for j,x in enumerate(a))
        J = (z[0]+z[-1])/2 - hinge(F(33,2),b)
        if not J:
            assert not A
        else:
            ratios.append(A/J)
    print('A/J knots',*(str(x) for x in ratios))
    assert max(ratios) == F(256,45) and min(ratios)>0



def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def powers(a, stop=64):
    n = len(a)
    out = [[[F(i==j) for j in range(n)] for i in range(n)]]
    for _ in range(stop):
        out.append(mul(out[-1],a))
    return out


def tr(a):
    return sum(row[i] for i,row in enumerate(a))


def circles(a):
    n = len(a)
    kernels = powers(a)
    z2,z33,z64 = [tr(kernels[j]) for j in (2,33,64)]
    d1=d2=F(0)
    for i,row in enumerate(a):
        for j,b in enumerate(row):
            p=b*b/z2
            d=kernels[32][i][j]/b
            d1+=p*d
            d2+=p*d*d
    assert d1==z33/z2 and d2==z64/z2
    assert d2/d1**2 == z2*z64/z33**2 > 1
    return d2/d1**2


def paths():
    a = [[F(2,3) if i==j else F(1,6) for j in range(3)] for i in range(3)]
    kernels = powers(a)
    for i,x in enumerate(kernels):
        assert tr(x)==1+2*F(1,2)**i
    z2,z33,z64 = [tr(kernels[j]) for j in (2,33,64)]
    ratio=circles(a)
    assert ratio == z2*z64/z33**2
    square = powers([[x*x for x in row] for row in a],32)[32]
    raw_second = 3**31 * sum(map(sum,square)) / z2
    factor = raw_second / (z64/z2)
    assert factor == F(3,2)**32 / z64 > 400000
    # Strictly positive symmetric kernel with nonconstant top vector.
    k = [[F(x) for x in row] for row in [[6,1,1],[1,5,2],[1,2,4]]]
    assert circles(k)==circles([[F(7,5)*x for x in row] for row in k])
    print('Z3 relative second moment',ratio,'single-path inflation',factor)


def segment_check():
    # Verify the elementary grid identities needed by the q=2 extension.
    for z in (F(0),F(1,4),F(1),F(2)):
        short = [2-z,z-1,0]
        long = [0,2-z/2,z/2-1]
        assert [x-y for x,y in zip(short,long)] == [(1-z/2)*v for v in (2,-3,1)]
    u,v=F(5,4),F(3,2)
    assert 1<u<v<=2 and 3*u<=4 and 2*4==8
    assert u*v**2-v*u**2>0
    # Coercivity constant in (9) from the target minimum length.
    assert F(1,2)*4*8*32*4**4==2**17
    # Energy truncation constant is the integral of the exact Green kernel.
    a=[F(1,45),F(43,35),F(29,15),F(8,3)]
    assert sum(x*3*4**j for j,x in enumerate(a))==F(65059,105)
    print('interpolation',u,v,'heat-tail multiplier',2**17)


def area():
    # The improved constant uses the upper bound from AREA93.
    gamma = F(516660,100000)
    short_min = 4*8*32*(1-F(1,4**2)-F(1,8**2)-F(1,32**2))
    assert short_min == 943
    short_max = 4*8*32+4*8+4+gamma-1
    middle_max = F(4*8*32,11)+F(4*8*11,4)+F(4*8*4,4)+16*(gamma-1)
    assert middle_max<280
    assert short_min/2-middle_max>191 and short_max/2<533
    assert short_min/2-middle_max-16*(6-gamma)>178
    print('area bounds',short_min/2-middle_max,short_max/2)


def main():
    r,Q,a = primary()
    complete(r,Q)
    endpoints(a)
    segment_check()
    paths()
    area()


if __name__ == '__main__':
    main()


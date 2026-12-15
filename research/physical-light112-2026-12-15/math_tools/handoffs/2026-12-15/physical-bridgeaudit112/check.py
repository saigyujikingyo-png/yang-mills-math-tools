"""Independent finite checks for physical-bridgeaudit112. Read-only, Python 3."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, exp, expm1, sqrt


def grid():
    for k in (2, 3):
        K, n = k**4, (2*k)**4
        theta = Q(1, 3*(2*k)**2)
        d = theta.denominator
        assert n*theta**2 == Q(1, 9)
        assert (1-theta**2)**n >= Q(8, 9)
        # Sum over the number of + sites. Work with integer masses before
        # normalization to avoid products of distinct posterior denominators.
        den = 2*(2*d)**n
        rounded = Counter()
        same = Counter()
        for j in range(n+1):
            a = comb(n, j)*(d+1)**j*(d-1)**(n-j)
            b = comb(n, j)*(d-1)**j*(d+1)**(n-j)
            lo = 2*((2*(a-b))//(a+b))
            upper = (4*(a-b)-lo*(a+b))//2
            lower = a+b-upper
            assert min(upper, lower) >= 0 and -4 <= lo <= 2
            assert lo*lower+(lo+2)*upper == 4*(a-b)
            rounded[j, lo] += lower
            rounded[j, lo+2] += upper
            same[j, 4] += a
            same[j, -4] += b
        assert sum(rounded.values()) == sum(same.values()) == den
        second = Q(sum(s*s*w for (_, s), w in rounded.items()), den)
        assert second <= 1+Q(16, 9)
        mix = 12/(16-second)
        assert 0 < mix < 1
        # Coefficients of 1, U_i, U_i U_j and X_0 U_i after symmetrization.
        for stat, expected in (
                (lambda j, s: 1, 1),
                (lambda j, s: Q(s, 4), 0),
                (lambda j, s: Q(s*s-4, 12), 0),
                (lambda j, s: Q((2*j-n)*s, 4*n), theta)):
            totals = [sum(stat(j, s)*w for (j, s), w in table.items())
                      for table in (rounded, same)]
            assert (mix*totals[0]+(1-mix)*totals[1])/den == expected
        assert 2*theta**2 == Q(1, 72*K)
        r = Q(k*k, k*k+1)
        assert (1-r)**2 == r*r/K
        assert (r*r*(2*(1-Q(1,k))+6*(Q(1,k)-Q(1,K)))
                +4*r*(1-Q(1,k))) <= 6*r*(1-Q(1,K))
        print("grid", k, "visible cells", K, "MSE", 2*theta**2)
    for nbits in (3, 5, 8):
        # All proper restrictions of a parity slice are independent fair bits.
        for mask in range((1 << nbits)-1):
            counts = Counter((x.bit_count() % 2, x & mask)
                             for x in range(1 << nbits))
            assert len(counts) == 2**(mask.bit_count()+1)
            assert len(set(counts.values())) == 1


# Affine transformations x -> a*x+b over F_3. The six elements form S_3.
H = tuple(product((1, -1), range(3)))
I = (1, 0)


def mul(g, h):
    return (g[0]*h[0], (g[0]*h[1]+g[1]) % 3)


def inv(g):
    return (g[0], -g[0]*g[1] % 3)


def word(*terms):
    z = I
    for g in terms:
        z = mul(z, g)
    return z


@lru_cache(None)
def orbit(values):
    return min(tuple(word(k, g, inv(k)) for g in values) for k in H)


def adjacent_site(x, i, period):
    return x[:i]+((x[i]+1) % period,)+x[i+1:]


def cube_and_stars():
    # Seven edges of the unit cube are gauged to 1. The five free edges
    # are enumerated explicitly. The boundary words use their actual order.
    sites = list(product(range(2), repeat=3))
    edges = [(v, i) for v in sites for i in range(3) if not v[i]]
    tree = set()
    for v in sites[1:]:
        i = v.index(1)
        tree.add((adjacent_site(v, i, 2), i))
    free = sorted(set(edges)-tree)
    assert len(tree) == 7 and len(free) == 5
    faces = [(v, i, j) for v in sites for i, j in combinations(range(3), 2)
             if not v[i] and not v[j]]
    hist = Counter()
    for values in product(H, repeat=5):
        field = dict.fromkeys(tree, I)
        field.update(zip(free, values))
        bad = 0
        for v, i, j in faces:
            curl = word(field[v,i], field[adjacent_site(v,i,2),j],
                        inv(field[adjacent_site(v,j,2),i]), inv(field[v,j]))
            bad += curl != I
        hist[bad] += 1
    assert hist[0] == 1 and hist[1] == 0
    print("cube bad-face histogram", sorted(hist.items()))

    sites = list(product(range(4), repeat=4))
    cubes = {}
    face_cubes = defaultdict(list)
    stars = defaultdict(set)
    for v in sites:
        for axes in combinations(range(4), 3):
            boundary = set()
            for a in axes:
                ij = tuple(i for i in axes if i != a)
                for base in (v, adjacent_site(v, a, 4)):
                    boundary.add((base, ij))
            cubes[v, axes] = boundary
            for f in boundary:
                face_cubes[f].append((v, axes))
    adj = {f: set().union(*(cubes[c] for c in cs))-{f}
           for f, cs in face_cubes.items()}
    assert len(adj) == 6*4**4
    for f, cs in face_cubes.items():
        assert len(cs) == 4 and len(adj[f]) == 20
        for c, d in combinations(cs, 2):
            assert cubes[c] & cubes[d] == {f}
            if c[1] == d[1]:  # cubes on opposite sides of this face
                assert not any(adj[g] & (cubes[d]-{f}) for g in cubes[c]-{f})
        v, (i,j) = f
        for a, b in ((i,j), (j,i)):
            stars[v, a].add(f)
            stars[adjacent_site(v,b,4), a].add(f)
    assert len(stars) == 4*4**4
    assert all(len(s) == 6 for s in stars.values())
    assert len(set(map(frozenset, stars.values()))) == len(stars)
    # 3 < pi < 22/7 suffices at both integer thresholds.
    assert 6*Q(11, 3)/9 < 4 < 12*Q(11, 3)/Q(22, 7)**2
    print("4D faces", len(adj), "distinct six-face edge stars", len(stars))


HOM = [h for h in product(H, repeat=4)
       if all(mul(g, k) == mul(k, g) for g, k in combinations(h, 2))]
BASIS = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
TARGET = (BASIS[0], BASIS[2], BASIS[3])
SPACE = BASIS[1:]


def product_matrix(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def branch():
    assert len(HOM) == 126
    joint = Counter((orbit(h[1:]), orbit((h[0],)+h[2:])) for h in HOM)
    labels = sorted({x for x, _ in joint})
    assert len(labels) == 21
    m = [[Q(joint[x, y], 6) for y in labels] for x in labels]
    assert all(sum(row) == 1 for row in m)
    assert m == list(map(list, zip(*m)))
    assert sum(map(max, m))/21 == Q(26, 63)
    idx = [labels.index(orbit((g, I, I))) for g in (I, (-1, 0), (1, 1))]
    a, b, c = [[6*m[i][j] for j in idx] for i in idx]
    assert (a,b,c) == ([1,3,2], [3,3,0], [2,0,4])
    det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
              for i in range(3))/216
    assert det == -Q(1,6)
    cube = product_matrix(product_matrix(m,m),m)
    tv = sum(abs(u-v) for r,s in zip(m,cube) for u,v in zip(r,s))/42
    assert tv == Q(65,2268)
    print("commuting tuples", len(HOM), "classes", len(labels),
          "block det", det, "TV/6", tv/6)


@lru_cache(None)
def evaluate(h, w):
    return word(*(g for g, n in zip(h, w) for _ in range(n % 6)))


def guess(components):
    tab = defaultdict(Counter)
    for h in HOM:
        visible = tuple(orbit(tuple(evaluate(h, w) for w in component))
                        for component in components)
        target = orbit((h[0], h[2], h[3]))
        tab[visible][target] += 1
    return sum(max(row.values()) for row in tab.values())


def rank(rows, p):
    pivot = {}
    for v in rows:
        row = [a % p for a in v]
        for i in range(4):
            if row[i] == 0:
                continue
            if i not in pivot:
                pivot[i] = [a*pow(row[i], -1, p) % p for a in row]
                break
            row = [(a-row[i]*b) % p for a,b in zip(row,pivot[i])]
    return len(pivot)


def graph_formula():
    def basis(r, s, scale):
        vecs = TARGET[:s]+(BASIS[1:2] if r > s else ())
        return tuple(tuple(x*scale for x in v) for v in vecs)
    cases = [(s+i, s) for s in range(4) for i in range(2)]
    for (r,s), (R,S) in product(cases, repeat=2):
        w = basis(r,s,3)+basis(R,S,4)
        for p, rr, ss in ((2,r,s), (3,R,S)):
            assert rank(w,p) == rr and rank(w+TARGET,p) == rr+3-ss
        u = 2**(1-r+s)
        v = 3**(1-R+S)
        b2 = 3*(2**r-1)*u
        b3 = (3**R-1+(S<3)*(3**(R-S)-1))*v
        zero = max(1+3*(u-1)+(v-1), 3*u*(s<3), 2*v*(S<3))
        actual = guess((w,))
        assert actual == b2+b3+zero
        assert (actual == 126) == (s == S == 3)
    assert guess(((),)) == 6
    assert guess((SPACE,)) == guess((SPACE, SPACE)) == 52
    assert guess((BASIS,)) == guess((TARGET,)) == 126
    separate = guess(tuple((v,) for v in TARGET))
    assert Q(separate,126) == Q(5,7)
    print("visible winding ranks", len(cases)**2, "seam", Q(52,126),
          "three separate cycles", Q(separate,126))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mv(a, x):
    return [dot(row, x) for row in a]


def scaled(s, x):
    return [s*u for u in x]


def add(x,y):
    return [a+b for a,b in zip(x,y)]


def length(x):
    return sqrt(dot(x,x))


def heat():
    # Two balanced signs s,t with correlation 3/5. In the orthonormal basis
    # ((s-3t/5)/(4/5), t) heat-bath complements for s,t are the following
    # projections. Freeze t. The initial reading is the sign s.
    R, D = Q(3,5), Q(4,5)
    f1, f2 = [D,0], [0,R]
    f = add(f1,f2)
    wall = [-R,D]
    c = R*D
    q1 = [[1,0],[0,0]]
    q2 = [[a*b for b in wall] for a in wall]
    A = [add(a,b) for a,b in zip(q1,q2)]
    assert product_matrix(q1,q2) != product_matrix(q2,q1)
    for q in (q1,q2):
        assert product_matrix(q,q) == q
    basis = ((1-R, (1,2)), (1+R, (2,-1)))
    for lam, v in basis:
        assert mv(A,v) == scaled(lam,v)
        # Exact Duhamel coefficients of exp(lam*t), exp((lam-1)*t), 1.
        assert dot(v,f2) == c*dot(v,wall)/lam
        assert dot(v,f1) == -c*dot(v,wall)/(lam-1)
        assert dot(v,f) == c*dot(v,wall)*(1/lam-1/(lam-1))
    print("two-spin projection identities exact", [lam for lam,_ in basis])

    residual = 0
    tests = 0
    for t, gap in product((0.25,0.5,1.,2.), (1.6,2.,3.)):
        cutoff, b = 1., t+gap
        assert cutoff >= 1.5/gap
        V = add(scaled(exp(-t),f1), f2)
        B = c*(t+expm1(-t))
        IB = c*(t*t/2-t-expm1(-t))
        J = c*c*(t+2*expm1(-t)-expm1(-2*t)/2)
        assert min(B,IB,J)>0 and B*B <= t*J
        p, high, low = 0., 0., 0.
        for lam,v in basis:
            lam = float(lam)
            I = expm1(lam*t)/lam
            I_shift = expm1((lam-1)*t)/(lam-1)
            I_linear = (t*exp(lam*t)-I)/lam
            duhamel = c*(I-I_shift)
            parts = exp(lam*t)*B-lam*c*(I_linear-I+I_shift)
            actual = exp(-lam*b)*dot(v,f)
            predicted = exp(-lam*gap)*dot(v,V)-exp(-lam*b)*duhamel*dot(v,wall)
            residual = max(residual,abs(actual-predicted),abs(duhamel-parts))
            p += actual**2/dot(v,v)
            if lam > cutoff:
                high += actual**2/dot(v,v)
            else:
                low += dot(v,f)**2/dot(v,v)
        for charge in (sqrt(J/2), sqrt(cutoff)*B,
                       sqrt(cutoff)*B+cutoff**1.5*IB):
            norm_bound = exp(-gap*cutoff)*(length(V)+charge)
            assert high <= norm_bound**2 and low >= p-norm_bound**2
            tests += 1
    assert residual < 1e-13
    print("continuous Duhamel / parts / high spectrum (floating)", tests,
          "max residual", format(residual,".3g"))


if __name__ == "__main__":
    grid()
    cube_and_stars()
    branch()
    graph_formula()
    heat()
    print("physical-bridgeaudit112 checks passed")

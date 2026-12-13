"""Finite audits for physical-coarse95.  Python standard library, no writes."""
from __future__ import annotations

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import prod
from pathlib import Path
import re

getcontext().prec = 54
D = Decimal
ZERO = D(0)
TOL = D("1e-39")
HERE = Path(__file__).resolve().parent

SOURCES = {
    "YM/RG/Block.lean": "f6c75b9e072cf30c89a7a5974d62584d37e429cc575f0c2203dea0a6a7a3c341",
    "YM/RG/History.lean": "ab604669cec205cd92020d34e4e672417ab40a0f484621067803548ba7bf81f6",
    "YM/RG/Patch.lean": "c85cca3ad0fe6c6394a1396f076121f38e254a45b1573126c9560d4c39577e2a",
    "YM/Gauge/Lie.lean": "800d00fc9afb8f5bd4591a55dd3664454074802f183dffbc7002169672dd54c4",
    "YM/Gauge/MatrixGroup.lean": "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
    "YM/Gauge/Colors.lean": "b908d8de3831e5bc9ba719d85304463c6c7387fba188c35b395944d487e5ab9c",
    "YM/Wilson/Law.lean": "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/OPE/Therm/Request.lean": "43416f627f4323b59456e004a0e4585b53f0a259fe6fedc130a296994fb67129",
    "YM/Lattice/Scale.lean": "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/R2I/Campaign/Clock.lean": "b4c719c05e87b703d00f10dca64d214b4ae7a6788e4fada52db65a8c188291c2",
    "YM/R2I/Campaign/Accepted.lean": "f8de63bddc4e08350cd6fbd632f73568365d07d76c3a0bcee242c62fba91399b",
    "YM/OPE/Measuring/Joined.lean": "43c9905f3b89f526726beca2138a299e0647bb0ec24b78b748a93042a3bac7a8",
}


def check_sources(root):
    ref = {}
    for line in (root / "SOURCES.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        ref[name] = digest
    for name, digest in SOURCES.items():
        assert sha256((root / name).read_bytes()).hexdigest() == ref[name] == digest, name
    print("October sources and archived manifest:", len(SOURCES), "hashes matched")


def links():
    count = 0
    for f in HERE.glob("*.md"):
        for link in re.findall(r"\]\(([^)]+)\)", f.read_text()):
            if "://" not in link:
                path = f.parent / link.split("#", 1)[0]
                assert path.is_file(), (f, path)
                count += 1
    print("local Markdown links:", count)


def transpose(x):
    return tuple(zip(*x))


def mul(a, b):
    assert len(a[0]) == len(b)
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in transpose(b)) for row in a)


def push(weights, fn):
    out = Counter()
    for word, wt in weights.items():
        out[fn(word)] += wt
    return out


def sub(word, indices):
    return tuple(word[i] for i in indices)


def marginal(weights, indices):
    return push(weights, lambda w: sub(w, indices))


def info(weights, left, right, cond=()):
    """Integer weights. Form the probability ratio exactly before taking its log."""
    a = left + cond
    b = right + cond
    joint = marginal(weights, left + right + cond)
    lm = marginal(weights, a)
    rm = marginal(weights, b)
    cm = marginal(weights, cond)
    total = sum(weights.values())
    out = ZERO
    cached = {}
    for key, wt in weights.items():
        xy = joint[sub(key, left + right + cond)]
        num = xy * cm[sub(key, cond)]
        den = lm[sub(key, a)] * rm[sub(key, b)]
        if (num, den) not in cached:
            cached[num, den] = (D(num) / den).ln()
        out += wt * cached[num, den]
    return out / total


def triangle(p, q):
    assert sum(p.values()) == sum(q.values())
    return sum((D((p[i] - q[i]) ** 2) / (p[i] + q[i])
                for i in p.keys() | q.keys()), ZERO) / (2 * sum(p.values()))


def close(a, b):
    assert abs(a - b) < TOL, (a, b)


def le(a, b):
    assert a <= b + TOL, (a, b)


class Circle:
    def __init__(self, half, R):
        self.half = half
        self.R = R
        self.n = len(half)
        self.L = R // 2
        self.step = mul(half, transpose(half))
        self.Z = sum(self.K(R)[i][i] for i in range(self.n))

    @lru_cache(None)
    def K(self, n):
        if n == 0:
            return tuple(tuple(int(i == j) for i in range(self.n))
                         for j in range(self.n))
        assert n > 0
        return mul(self.K(n - 1), self.step)

    def law(self, times):
        t = tuple(a % self.R for a in times)
        assert len(t) == len(set(t))
        ix = sorted(range(len(t)), key=t.__getitem__)
        pairs = tuple((i, j, self.K((t[j] - t[i]) % self.R))
                      for i, j in zip(ix, ix[1:] + ix[:1]))
        p = Counter()
        for word in product(range(self.n), repeat=len(t)):
            p[word] = prod(mat[word[i]][word[j]] for i, j, mat in pairs)
        assert sum(p.values()) == self.Z
        return p

    @lru_cache(None)
    def F(self, t):
        M = self.K(t)
        E = self.K(self.R - t)
        return sum((D(M[i][j] * E[i][j]) * D(M[i][j]).ln()
                    for i, j in product(range(self.n), repeat=2)), ZERO) / self.Z

    def C(self, s, h, v):
        return self.F(s) - self.F(s+h) - self.F(v) + self.F(v+h)

    def I(self, s):
        return self.F(s) + self.F(self.R-s) - 2*self.F(self.R) + D(self.Z).ln()

    def T(self, l, delta):
        p = self.law((0, l, -l-delta))
        return triangle(p, marginal(p, (0, 2, 1)))

    def midpoint(self, l, delta):
        d = self.K(delta // 2)
        G = mul(d, self.half) if delta % 2 else d
        assert mul(G, transpose(G)) == self.K(delta)
        tail = mul(self.K(self.L - delta - l), G)
        bridge = mul(mul(transpose(G), self.K(self.L-delta)), G)
        # The two middle nodes have the auxiliary alphabet of the positive factor.
        rows = Counter()
        for x, y in product(range(self.n), repeat=2):
            for b, c in product(range(len(G[0])), repeat=2):
                rows[x,y,b,c] = G[x][b]*self.K(l)[x][y]*tail[y][c]*bridge[c][b]
        assert sum(rows.values()) == self.Z
        return info(rows, (0,), (1,), (2,3))

    def oriented(self, l, delta, w):
        t = (0, l, -l-delta)
        p = self.law(tuple(i for j in t for i in (j-w,j+w)))
        q = marginal(p, (0,1,4,5,2,3))
        return triangle(p, q)

    def sweep(self, l, delta, k):
        times = tuple(-j*delta for j in range(k)) + (l,-l-k*delta)
        talt = tuple(-(j+1)*delta for j in range(k)) + (l,-l-k*delta)
        p, q = self.law(times), self.law(talt)
        for j in range(k):
            for b, whole in enumerate((p,q)):
                a = l + (j+b)*delta
                c = l + (k-j-b)*delta
                assert marginal(whole, (j,k,k+1)) == self.law((0,a,-c))
            le(triangle(marginal(p,(j,k,k+1)),marginal(q,(j,k,k+1))),
               triangle(p,q))
        le(triangle(p,q), 2*self.T(l,delta))
        # Layouts in (E4), with an uneven prior on the label.
        w1 = 13
        w2 = self.R - 2*l - k*delta - w1
        P, Q = Counter(), Counter()
        for j in range(k):
            a, c = l+j*delta, l+(k-j)*delta
            pj = self.law((0,a,a+w1,a+w1+c))
            qj = self.law((0,a,a+w1,-c))
            assert marginal(pj,(0,2,1)) == marginal(qj,(0,2,1))
            assert marginal(pj,(0,2,3)) == marginal(qj,(2,0,3))
            for z,x,u,y in pj:
                assert pj[z,x,u,y] == (self.K(a)[z][x]*self.K(w1)[x][u]*
                                        self.K(c)[u][y]*self.K(w2)[y][z])
                assert qj[z,x,u,y] == (self.K(a)[z][x]*self.K(w1)[x][u]*
                                        self.K(c)[z][y]*self.K(w2)[y][u])
                P[j,z,x,u,y] = (j+1)*pj[z,x,u,y]
                Q[j,z,x,u,y] = (j+1)*qj[z,x,u,y]
        ip = info(P, (0,), (1,2,3,4))
        iq = info(Q, (0,), (1,2,4))
        close(info(Q, (0,), (1,2,3,4)), iq)
        close(ip + info(P,(2,),(4,),(1,3)),
              info(P,(0,),(1,2,3)) + info(P,(0,),(1,3,4)) - info(P,(0,),(1,3)))
        le(ip, 2*iq)

    def audit(self):
        l, s, w = 18, 12, 1
        h, v = 2*s, self.L
        c = self.C(s,h,v)
        close(c,info(self.law((0,s,-h,v)),(0,),(1,),(2,3)))
        close(self.I(s),info(self.law((0,s)),(0,),(1,)))
        le(c,self.I(s)-self.I(s+h))
        # Exact endpoint laws for fully observed direction-sensitive collars.
        orient0 = self.oriented(l,0,w)
        assert orient0 > D("1e-18")
        close(self.T(l,0), ZERO)
        rev = self.law((-w,w,l-2*w,-l+2*w))
        le(triangle(rev,marginal(rev,(1,0,2,3))), 4*self.C(l-3*w,w,self.L-w))
        outer = self.law((0,l-2*w,l,2*l-2*w))
        turn = triangle(outer,marginal(outer,(0,2,1,3)))
        le(turn,triangle(rev,marginal(rev,(1,0,2,3))))
        for delta in (1,2,3):
            t = self.T(l,delta)
            mid = self.midpoint(l,delta)
            le(t, 2*mid)
            le(mid,self.C(l,delta,self.L))
            le(t, D(2*delta)*c/(l-s))
            le(t, self.T(l-1,delta))
            tr = self.oriented(l,delta,w)
            le(tr.sqrt(),6*self.C(l-3*w,w,self.L-w).sqrt()
               +(2*self.T(l-2*w,delta)).sqrt())
            le(tr.sqrt(),3*turn.sqrt()+(2*self.T(l-2*w,delta)).sqrt())
            le(tr, D(80*(w+delta))*c/(l-s))
            self.sweep(l,delta,4)
        # Coarse columns containing full band endpoints make the leakage explicit.
        B = self.law((-w,w,s-w,s+w,-h-w,-h+w,v-w,v+w))
        bc = info(B,(0,1),(2,3),(4,5,6,7))
        leak = (self.F(h-w)-self.F(h)+self.F(v-w)-self.F(v)
                -self.F(h+v-2*w)+self.F(h+v))
        B0 = self.law((0,-h,v))
        BW = self.law((0,-h-w,-h+w,v-w,v+w))
        close(info(BW,(0,),(1,2,3,4))-info(B0,(0,),(1,2)),leak)
        le(c, bc+leak)
        le((D(2)-D(2*w)/(h-w-s))*c,bc+self.C(s,h+w,v+w))
        print(f"{self.n} states: T(slice, delta=0) = 0, T(oriented collars, delta=0) = {orient0:.8E}")


def staircase():
    # All convex hinge rays on each grid.  Affine parts cancel identically.
    cases = 0
    for s in (6,9,12,19,28):
        for w in range(1, 5):
            for h in (2*s,2*s+w,3*s):
                v = s+h+3*w
                if h <= s+w:
                    continue
                for pivot in range(0,h+v+2*w+2):
                    def f(t):
                        return max(0,t-pivot)
                    def C(a,b):
                        return f(s)-f(s+a)-f(b)+f(b+a)
                    leak = (f(h-w)-f(h)+f(v-w)-f(v)
                            -f(h+v-2*w)+f(h+v))
                    assert leak >= 0
                    assert (h-s-w)*(leak-C(h+w,v+w)+C(h,v)) <= 2*w*C(h,v)
                    cases += 1
    print("integer convex hinge tests:", cases)


def mul_perm(a,b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in range(3))


def conjugate(a,b):
    return mul_perm(mul_perm(a,b), inverse(a))


def branch():
    S = tuple(permutations(range(3)))
    T = tuple(t for t in S if sum(i==v for i,v in enumerate(t))==1)
    assert len(T)==3
    # All assignments give the same isolated local orbits.  Only a common
    # conjugation can change the full based tuple once the tree is fixed.
    counts = []
    for m in range(1,8):
        orbits = Counter()
        for z in product(T, repeat=m):
            orbit = min(tuple(conjugate(g,x) for x in z) for g in S)
            orbits[orbit] += 1
        assert max(orbits.values()) <= 6
        assert len(orbits) == (3**m+3)//6
        entropy = sum((D(v)*(D(3**m)/v).ln() for v in orbits.values()),ZERO)/3**m
        le(m*D(3).ln()-D(6).ln(), entropy)
        counts.append(len(orbits))
    print("simultaneous S3 orbits, 1..7 isolated transpositions:", counts)
    # Real Gram matrix for Q8 x S3 in the designated 2+3 dimensional representation.
    # The normalized trace of q_i^* q_j is the Euclidean dot product in R^4.
    q8 = tuple(tuple(sign*int(i==j) for j in range(4))
               for i in range(4) for sign in (-1,1))
    pts = tuple(product(q8,S))
    gram = [[Fraction(2*sum(a*b for a,b in zip(q,r))
                      + sum(a==b for a,b in zip(s,t))) for r,t in pts] for q,s in pts]
    active = []
    for j in range(len(pts)):
        if gram[j][j] == 0:
            continue
        assert gram[j][j] > 0
        active.append(j)
        col = [row[j] for row in gram]
        for i in range(len(pts)):
            for k in range(len(pts)):
                gram[i][k] -= col[i]*col[k]/col[j]
    assert all(x==0 for row in gram for x in row)
    assert len(active) == 9
    print("exact Gram rank for Q8 x S3:",len(active))
    for radius in range(8,33):
        opposite, other = set(), set()
        for x,y,z in product(range(0,radius-1,4),repeat=3):
            assert (x,y+1,z,1) not in opposite
            opposite.add((x,y+1,z,1))
            other.update((a,0,0,1) for a in range(x))
            other.update((x,a,0,2) for a in range(y))
            other.update((x,y,a,3) for a in range(z))
            other.update(((x,y,z,1),(x,y,z,2),(x+1,y,z,2)))
        assert not opposite.intersection(other)
    print("probe handle and opposite-edge geometry: 25 radii")


def erase():
    """A noncommutative symmetry, ordinary and projected circles evaluated separately."""
    group = tuple(permutations(range(3)))
    h = len(group)
    states = tuple(product(range(2), group))
    def entry(i,g,j,k):
        rel = mul_perm(inverse(g),k)
        return 1 + 90*int(i==j and k==g) + (2+i+3*j)*int(rel==group[1+i+2*j])
    half = tuple(tuple(entry(*a,*b) for b in states) for a in states)
    R, l, k = 36, 8, 4
    circle = Circle(half,R)
    K = circle.K
    ids = range(circle.n)
    @lru_cache(None)
    def M(t):
        # h times B_t.  Each orbit is a complete regular S3 set.
        m = tuple(tuple(sum(K(t)[x][h*(y//h)+i] for i in range(h))
                        for y in ids) for x in ids)
        assert m == transpose(m)
        return m
    tr = sum(M(R)[i][i] for i in ids)
    d = D(h*circle.Z)/tr
    assert 1 < d < h
    @lru_cache(None)
    def f(t,x,y):
        value = D(h*K(t)[x][y])/M(t)[x][y]
        assert 0 < value <= h
        return value
    @lru_cache(None)
    def entropy(t):
        weights = {(z,x):K(t)[z][x]*K(R-t)[x][z] for z,x in product(ids,repeat=2)}
        assert sum(weights.values()) == circle.Z
        out = sum((wt*f(t,z,x).ln() for (z,x),wt in weights.items()),ZERO)/circle.Z
        le(d.ln(),out)
        le(out,D(h).ln())
        return out
    @lru_cache(None)
    def root(t,x,y):
        return f(t,x,y).sqrt()
    def loss(t,u):
        out = entropy(t)-entropy(t+u)
        le(0,out)
        return out
    for t in range(1,R-1):
        loss(t,1)
    # Check the two conditional sums behind (J1), (J2), without rounding.
    for t,u in ((l,1),(R-l-1,1),(l-2,2),(7,3)):
        c = R-t-u
        assert mul(M(t),K(u)) == M(t+u)
        assert mul(K(u),M(c)) == M(c+u)
        dist = ZERO
        for z,x,y in product(ids,repeat=3):
            wt = M(t)[z][x]*K(u)[x][y]*K(c)[y][z]
            dist += wt*(root(t,z,x)-root(t+u,z,y))**2
        le(dist/(h*circle.Z),loss(t,u))
    def orbit(p):
        return push(p,lambda word: tuple(i//h for i in word))
    @lru_cache(None)
    def experiment(t,u,other=0,detail=False):
        c = other or R-t-u
        b = R-t-u-c
        times = (0,t,t+u) + ((t+u+c,) if other else ())
        perm = (0,2,1) + ((3,) if other else ())
        p = circle.law(times)
        q = marginal(p,perm)
        full = triangle(p,q)
        reduced = triangle(orbit(p),orbit(q))
        err = loss(t,u)+loss(c,u)
        le(reduced,full)
        le(full,4*reduced+64*err)
        if not other:
            le(circle.T(t,u),4*full)
        if detail:
            om = Counter()
            projected = Counter()
            for word in p:
                z,x,y = word[:3]
                v = word[-1] if other else z
                amp = M(t)[z][x]*M(c)[y][v]
                om[word] = amp*K(u)[x][y]*(K(b)[v][z] if other else 1)
                projected[word] = amp*M(u)[x][y]*(M(b)[v][z] if other else 1)
            assert sum(om.values()) == h*tr
            assert sum(projected.values()) == h**(len(times)-1)*tr
            # Ordinary orbit law retains global winding information.  It differs
            # from the law with every edge in the time circle projected.
            op, oq = orbit(p), orbit(projected)
            assert any(op[i]*sum(projected.values()) != oq[i]*circle.Z for i in op)
            diff = left = right = ZERO
            for word,wt in om.items():
                z,x,y = word[:3]
                v = word[-1] if other else z
                wt2 = om[sub(word,perm)]
                harmonic = D(2*wt*wt2)/(wt+wt2)
                diff += harmonic*(root(t,z,x)*root(c,v,y)-root(t,z,y)*root(c,v,x))**2
                left += harmonic*f(c,v,y)*(root(t,z,x)-root(t+u,z,y))**2
                right += harmonic*f(t,z,x)*(root(c,v,y)-root(c+u,v,x))**2
            le(diff,4*(left+right))
            le(left/(h*tr),2*d*loss(t,u))
            le(right/(h*tr),2*d*loss(c,u))
            le(diff/(h*tr),8*d*err)
            assert full > reduced > 0
            print("S3",len(times),"columns, full / ordinary orbit T:",
                  f"{full:.8E}",f"{reduced:.8E}")
        return full,reduced
    experiment(l,1,detail=True)
    experiment(l-2,2,l-2,True)
    for u in (1,2):
        nr = [experiment(l-j*u,u)[1] for j in range(k)]
        wr = [experiment(l-j*u,u,l-j*u)[1] for j in range(k)]
        le(circle.T(l,u),16*sum(nr)/k + 512*(D(h)/d).ln()/k)
        le(experiment(l,u,l)[0],4*sum(wr)/k + 128*(D(h)/d).ln()/k)
        close(sum(loss(l-j*u,u) for j in range(k)),
              entropy(l-(k-1)*u)-entropy(l+u))


def moments():
    # On a 4^3 torus all characters are Gaussian integers.  Products in this
    # check stay below 2^53 and no floating point tolerance is needed.
    sites = tuple(product(range(4),repeat=3))
    basis = ((1,0,0),(0,1,0),(0,0,1))
    def add(x,y):
        return tuple((a+b)%4 for a,b in zip(x,y))
    def char(k,x):
        return (1,-1j,-1,1j)[sum(a*b for a,b in zip(k,x))%4]
    chars = {k:[char(k,x) for x in sites] for k in sites}
    def fft(field):
        return {k:sum(u*a for u,a in zip(chars[k],field)) for k in sites}
    def table(m,y):
        return [(m[k]*m[k].conjugate(),y[k]*m[k].conjugate(),
                *(m[k]*m[e]*m[add(k,e)].conjugate() for e in basis)) for k in sites]
    marker = {x:500*int(x==(0,0,0))+sum(i*i for i in x)%3 for x in sites}
    data = {x:(x[0]+2*x[1]*x[2])%7 for x in sites}
    m,y = fft(list(marker.values())),fft(list(data.values()))
    assert min(map(abs,m.values())) > 350
    t = table(m,y)
    for a in sites:
        s = fft([marker[add(x,a)] for x in sites])
        z = fft([data[add(x,a)] for x in sites])
        assert table(s,z)==t
        phase = {k:char(k,a).conjugate() for k in sites}
        for k in sites:
            assert s[k]==m[k]*phase[k] and z[k]==y[k]*phase[k]
            assert all(phase[add(k,e)]==phase[k]*phase[e] for e in basis)
    print("exact Fourier marker products and phase recursions:",len(sites),"translations")


def main():
    parser = ArgumentParser()
    parser.add_argument("--october", type=Path)
    args = parser.parse_args()
    if args.october:
        check_sources(args.october)
    cases = (
        ((49,1,1),(1,49,2)),
        ((61,1,2,1),(1,60,1,1),(1,2,60,1)),
        ((75,1,2,1),(1,72,1,1),(2,1,73,1)),
    )
    for half in cases:
        Circle(half,96).audit()
    staircase()
    branch()
    erase()
    moments()
    links()
    print("all checks passed")


if __name__ == "__main__":
    main()


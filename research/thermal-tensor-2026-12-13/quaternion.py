"""Exact finite Q8 comparison. Standard library, no files written.

Conventions agree with physical-balance92/rotor.py at e81305ce408f.
We use Python integers, including matrix powers, throughout.
"""
from collections import Counter
from itertools import combinations, product
from math import isqrt

UNIT = 10**40
SCALE = 10**15


def up(a, b):
    return -((-a) // b)


def enclose(n, d):
    return [n*SCALE//d, up(n*SCALE, d)]


def mul(i, j):
    a, b = i & 3, j & 3
    sign = 4 if a and b and (a == b or b != 1+a%3) else 0
    return i ^ j ^ sign


def inv(i):
    return i ^ (4 if i & 3 else 0)


def t(i):
    return int(i == 0) - int(i == 4)


class Rotor:
    """Single spatial vertex, three loops, exact temporal Gauss average."""
    def __init__(self):
        group = range(8)
        self.conj = [[mul(mul(g, i), inv(g)) for i in group] for g in group]
        def orbit(v):
            return min(tuple(r[x] for x in v) for r in self.conj)
        hist = Counter(orbit(v) for v in product(group, repeat=3))
        self.reps = reps = sorted(hist)
        where = {v:i for i,v in enumerate(reps)}
        self.n = n = len(hist)
        self.ids = ids = range(n)
        assert n == 176
        self.mult = [hist[v] for v in reps]
        self.mag = [3+sum(t(mul(mul(x,y), inv(mul(y,x))))
                          for x,y in combinations(v,2)) for v in reps]
        self.gens = []
        for f in [
            lambda x:(x[1], x[2], x[0]), lambda x:(x[1], x[0], x[2]),
            lambda x:(x[0]^4, x[1], x[2]), lambda x:(inv(x[0]), x[1], x[2]),
            lambda x:tuple((0,2,1,7,4,6,5,3)[u] for u in x),
            lambda x:tuple((0,2,3,1,4,6,7,5)[u] for u in x)
        ]:
            p = [where[orbit(f(v))] for v in reps]
            assert sorted(p) == list(ids)
            self.gens.append(p)
        self.class_of = [-1]*n
        self.counts = []
        for i in ids:
            if self.class_of[i] >= 0:
                continue
            c = len(self.counts)
            todo = [i]
            self.class_of[i] = c
            self.counts.append(1)
            while todo:
                j = todo.pop()
                for p in self.gens:
                    v = p[j]
                    if self.class_of[v] < 0:
                        todo.append(v)
                        self.class_of[v] = c
                        self.counts[-1] += 1
        self.pair = [[-1]*n for _ in ids]
        self.repr = []
        self.cnt = []
        for a, b in product(ids, repeat=2):
            if self.pair[a][b] >= 0:
                continue
            c = len(self.repr)
            self.repr.append((a,b))
            self.cnt.append(1)
            self.pair[a][b] = c
            todo = [(a,b)]
            while todo:
                i,j = todo.pop()
                for g in self.gens:
                    u,v = g[i], g[j]
                    if self.pair[u][v] < 0:
                        self.cnt[-1] += 1
                        self.pair[u][v] = c
                        todo.append((u,v))
        self.pairs = [(i,j,self.cnt[c]) for c,(i,j) in enumerate(self.repr)]
        assert len(self.counts) == 7 and len(self.repr) == 228
        assert sum(self.cnt) == n*n
        self.electric = [
            [3+sum(t(mul(x,inv(row[y]))) for x,y in zip(reps[a],reps[b]))
             for row in self.conj] for a,b in self.repr
        ]
        # Verify that no time/spatial orientation has been dropped.
        for i,j in product(ids, repeat=2):
            vals = [3+sum(t(mul(x,inv(row[y]))) for x,y in zip(reps[i],reps[j]))
                    for row in self.conj]
            assert sorted(vals) == sorted(self.electric[self.pair[i][j]])

    def multiply(self, a, b):
        v = [sum(a[i][h]*b[h][j] for h in self.ids) for i,j in self.repr]
        return [[v[z] for z in row] for row in self.pair]

    def trace(self, a):
        return sum(a[i][i] for i in self.ids)

    def initialize(self, b):
        d = [g*b**q for g,q in zip(self.mult,self.mag)]
        e = [sum(b**x for x in y) for y in self.electric]
        self.magnetic = d
        self.base = [[d[j]*e[p] for j,p in enumerate(row)] for row in self.pair]
        for i,j in product(self.ids, repeat=2):
            a,c = self.repr[self.pair[i][j]]
            assert self.base[i][j] == self.base[a][c]
            assert d[i]*self.base[i][j] == d[j]*self.base[j][i]
        self.powers = {0:[[int(i == j) for j in self.ids] for i in self.ids],
                       1:self.base}
        self.b = b
        self.s = 2*b
        self.Z = self.trace(self.power(self.s))

    def power(self, n):
        assert isinstance(n,int) and n>=0
        if n not in self.powers:
            self.powers[n] = self.multiply(self.power(n//2), self.power(n-n//2))
        return self.powers[n]

    def perron(self):
        # The original time matrix is a positive diagonal similarity of a
        # symmetric matrix. Use Collatz on the positive orbit representatives.
        v = self.power(self.s)
        x = [UNIT]*self.n
        for _ in range(70):
            y = [sum(a*b for a,b in zip(row,x)) for row in v]
            top = max(y)
            x = [a*UNIT//top for a in y]
        assert min(x)>0
        y = [sum(a*b for a,b in zip(row,x)) for row in v]
        return ([min(a*SCALE//(self.Z*b) for a,b in zip(y,x)),
                 max(up(a*SCALE, self.Z*b) for a,b in zip(y,x))],
                [min(self.Z*b*SCALE//a for a,b in zip(y,x)),
                 max(up(self.Z*b*SCALE, a) for a,b in zip(y,x))])

    def open_end(self, d):
        """Compress by seven invariant classes and bound the Perron root."""
        assert 1<=d<=self.b
        z = self.Z
        A, B = self.power(d), self.power(self.s-2*d)
        C, ns = self.class_of, self.counts
        ids = range(len(ns))
        lo = [[0]*len(ns) for _ in ids]
        hi = [[0]*len(ns) for _ in ids]
        mass = 0
        # Products of directed matrix entries round the loop are invariant
        # under diagonal similarity. Rounding occurs only at square roots.
        for u,v,count in self.pairs:
            if not B[u][v]:
                continue
            y = [0]*len(ns)
            for x in self.ids:
                num = A[x][u]*B[u][v]*A[v][x]
                mass += count*num
                y[C[x]] += isqrt((num*UNIT**2)//z)
            for i in ids:
                for j in ids:
                    lo[i][j] += count*y[i]*y[j]
                    hi[i][j] += count*(y[i]+ns[i])*(y[j]+ns[j])
        assert mass == z
        v = [UNIT]*len(ns)
        for _ in range(120):
            a = [sum(lo[i][j]*v[j] for j in ids)//ns[i] for i in ids]
            den = max(a)
            v = [max(1,UNIT*r//den) for r in a]
        l = min(SCALE*sum(lo[i][j]*v[j] for j in ids)//(ns[i]*UNIT**2*v[i])
                for i in ids)
        u = max(up(SCALE*sum(hi[i][j]*v[j] for j in ids),ns[i]*UNIT**2*v[i])
                for i in ids)
        def value(x):
            den = sum(n*t*t for n,t in zip(ns,x))*UNIT**2
            def q(a):
                return sum(a[i][j]*x[i]*x[j] for i in ids for j in ids)
            return [SCALE*q(lo)//den,up(SCALE*q(hi),den)]
        assert 0<l<=u<=SCALE+1
        # A simple physical trial, not fitted to H_d.  The relative squared
        # amplitudes equal the orbit multiplicity times a magnetic weight.
        def trial(weights):
            w = [weights[C.index(i)] for i in ids]
            assert all(weights[x]==w[C[x]] for x in self.ids)
            a = [isqrt(u*UNIT**2) for u in w]
            den = UNIT**4*sum(weights)
            return [SCALE*sum(a[i]*a[j]*lo[i][j] for i in ids for j in ids)//den,
                    up(SCALE*sum((a[i]+1)*(a[j]+1)*hi[i][j] for i in ids for j in ids),den)]
        return dict(d=d, optimum=[l,u], frozen=value(v), uniform_orbit=value([1]*len(ns)),
                    haar=trial(self.mult), magnetic=trial(self.magnetic), class_amplitudes=v)

    def insert(self, m, k, weight):
        """Bound exact conditional ticket switch by rounding each summand."""
        s = self.s
        a,b,c = self.power(k*s),self.power((k+1)*s),self.power((m-k)*s)
        z = sum(n*a[i][j]*c[j][i] for i,j,n in self.pairs)
        assert z==self.trace(self.power(m*s))
        l = 0
        for i,j,n in self.pairs:
            u = a[i][j]*c[j][i]*n
            v = weight*b[i][j]
            l += UNIT*u*v//(z*(v+self.Z*a[i][j]))
        return [l*SCALE//UNIT, up((l+len(self.pairs))*SCALE, UNIT)]

    def sample_budget(self,d):
        """R=4d. Average eigencoordinate costs of *true* antipodal reports."""
        A,B,F=self.power(d),self.power(2*d),self.power(4*d)
        z=self.trace(F)
        diag=[F[i][i] for i in self.ids]
        assert sum(c*B[i][j]*B[j][i] for i,j,c in self.pairs)==z
        chi_low=chi_hi=s2_low=s2_hi=tv=0
        for i,j,c in self.pairs:
            e=B[i][j]*B[j][i]
            tv+=c*abs(e*z-diag[i]*diag[j])
            chi_low+=c*e*e*UNIT//(diag[i]*diag[j])
            chi_hi+=up(c*e*e*UNIT,diag[i]*diag[j])
            row=[A[i][x]*A[x][j] for x in self.ids]
            assert sum(row)==B[i][j]
            # sum_x (P(x|i,j))^2/rho(x)
            y=sum(r*r*z*UNIT//(B[i][j]**2*diag[x]) for x,r in enumerate(row))
            s2_low+=c*e*y*y//(z*UNIT)
            s2_hi+=up(c*e*(y+self.n)**2,z*UNIT)
        assert chi_low<=chi_hi and s2_low<=s2_hi
        v_lo=max(0,s2_low-chi_hi)
        v_hi=s2_hi-chi_low
        assert 0<=v_lo<=v_hi
        assert v_hi-v_lo<10**20
        # integer number sufficient for expected L1 error <= 1/20
        budget=max(1,up(400*v_hi,UNIT))
        assert budget*UNIT>=400*v_hi
        return dict(R=4*d,b=d,independent_l1=enclose(tv,z*z),
                    anchored_variance=[v_lo*SCALE//UNIT,up(v_hi*SCALE,UNIT)],
                    independent_chi2=[(chi_low-UNIT)*SCALE//UNIT,up((chi_hi-UNIT)*SCALE,UNIT)],
                    draws_expected_l1_at_most_05=budget)

    def result(self,b):
        self.initialize(b)
        lam, K = self.perron()
        layers = [self.open_end(d) for d in sorted(set([1,b//2,b]))]
        assert all(a["optimum"][1] < c["optimum"][0] for a,c in zip(layers,layers[1:]))
        low,high = layers[-1]["optimum"]
        assert low<=lam[1] and high>=lam[0]
        assert high-low<=4
        m=16
        arm = []
        for k in (1,4,7,8):
            p = self.insert(m,k,128)
            assert p[0]*(128*SCALE+K[0])<=128*SCALE**2
            assert p[1]*10>SCALE*5
            arm.append([k,p])
        assert all(pair[1][1]<=nxt[1][0]+2 for pair,nxt in zip(arm,arm[1:]))
        # Triangle with a long edge. The thermal trace multiplier is exact.
        Z = self.Z
        W = self.trace(self.power(m*self.s))
        D = self.trace(self.power((m+2)*self.s))
        tri = enclose(D, Z*Z*W)
        assert tri[0]*K[0]**2 <= SCALE**3
        assert tri[1]**m*SCALE**(m+2) >= lam[0]**(2*m+2)
        return dict(b=b,s=self.s,lambda_max=lam,K=K,open=layers,insert=arm,triangle=tri,
                    samples=[self.sample_budget(u) for u in sorted(set([1,b//2,b]))])


def check():
    rotor = Rotor()
    return dict(unit=SCALE, n_orbits=rotor.n, ordered_pairs=len(rotor.repr),
                classes=rotor.counts, m=16, weight=128,
                rows=[rotor.result(b) for b in (2,4,8,12)])


if __name__=="__main__":
    import json
    print(json.dumps(check(),ensure_ascii=False,indent=2))

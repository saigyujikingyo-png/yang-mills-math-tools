"""Independent arithmetic and finite model checks for physical-confinement86.

Standard library by default. Pass --numpy for randomized matrix-kernel checks.
Run from any directory. This script does not fetch data or write files.
"""

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
import random
import re

HERE = Path(__file__).resolve().parent


def log2_enclosure():
    # log 2 = 2 atanh(1/3)
    p = Q(1, 3)
    val = 2 * sum(p ** (2*i + 1) / (2*i + 1) for i in range(25))
    return val, val + 2 * p**51 / (51 * (1-p*p))


def constants():
    lo, hi = log2_enclosure()
    assert lo > Q(2, 3)
    assert 192000 * hi < 133085 and 192000 * lo > 133084
    assert 8 * 5 * lo / 7 > Q(396, 100)
    assert Q(7, 8) / Q(9, 16) * Q(71, 1000) > Q(1, 10)
    assert 2 * Q(1, 32) - 2 * Q(1, 1024) > Q(52, 1000)
    assert Q(729, 784) / 75 < Q(1, 80)
    assert (400 * factorial(9) <
            sum(8**i * (factorial(9) // factorial(i)) for i in range(10)))
    assert (Q(1, 2) * Q(16, 15)**2)**4 < Q(1, 8)
    # Universal SINGLE bound after dividing (48) by K b^2.
    # Every displayed term is decreasing in K>=4, b>=4/3.
    k, b = Q(4), Q(4, 3)
    bound = (1350 + Q(45)/k + Q(9, 64)*Q(41,10)/(k*b)
             + (450 + Q(3,2)/k)/(1000*k*b)
             + (225 + Q(1,8)/(k*b))*Q(201,100)/16)
    assert bound < 1400
    for k in range(1, 41):
        K = k*k
        D = 4*K-1
        assert K*K*2**(D+1) <= 2**(2*D)
        assert 7*2**(24*D) <= 2**(25*D)
        assert 192*D//2 % (4*D) == 0
        if k <= 11:
            assert comb(17*D, D) < 2**(6*D)
        for n in range(8):
            L = 96*D*2**n
            assert 9*L >= 16*2*D*(25+2**n)
    with localcontext() as ctx:
        ctx.prec = 60
        x = Decimal("3.889")
        q = Decimal(7)/4
        r = (-x).exp()
        z = r ** (q-1)
        cost = ((1+r)*(1+r).ln()/r*(1+r**q)+(1+r)*x*z)/(1-z)
        assert 3*cost < x
        print("SINGLE bound =", float(bound), "< 1400; K=4 log2 threshold",
              (Decimal(192000)*Decimal(2).ln()).quantize(Decimal("0.001")))
    print("FLUX dyadic constants, 40 ranks, 8 cooling steps each")


def poly_product(roots):
    coeff = [Q(1)]
    for root in roots:
        coeff = [a - root*b for a,b in zip(coeff+[Q(0)], [Q(0)]+coeff)]
    return coeff


def recurrence():
    # Make B's large roots match the square of A without having an
    # integer coefficient for A's own top root. Then perturb A by a tail.
    # Also run a distinct A and B with surplus negative atoms.
    for k in (1, 2, 3):
        K, D = k*k, 4*k*k-1
        for stride in (1, 2):
            L = 4*D*stride
            J = 4*L
            for kind in (0, 1):
                if not kind:
                    a = [Q(1)]*k + [Q(1,2)]*(2*k*(k-1))
                    b = ([Q(1)] + [Q(1,2)]*(4*(k-1))
                         + [Q(1,4)]*(4*(k-1)**2))
                    a += [Q(1,128)]*K
                else:
                    a = [Q(1)]*K + [Q(1,64)]*K
                    b = [Q(1)]*K + [Q(1,256)]*(2*K+1)
                def moments(roots):
                    return [Q(0)] + [
                        sum(n*x**j for x, n in Counter(roots).items()) / K
                        for j in range(1,J+1)
                    ]
                A, B = moments(a), moments(b)
                E = [A[j]**2-B[j] for j in range(J+1)]
                assert all(Q(0) <= E[j] <= A[j]**2/16 for j in range(1,L+1))
                roots = [Q(1)]
                for v in (b+[Q(0)]*(2*K))[:2*K-1]:
                    roots.extend([v**stride]*2)
                coeff = poly_product(roots)
                assert len(coeff) == D+1
                assert sum(abs(c) for c in coeff) <= 2**D
                inverse = [Q(1)]
                for n in range(1,4*D+1):
                    val = -sum(coeff[i]*inverse[n-i] for i in range(1,min(n,D)+1))
                    assert 0 <= val <= comb(n+D-1,D-1)
                    inverse.append(val)
                for j in range(L+1,J+1):
                    value = sum(c*E[j-i*stride] for i,c in enumerate(coeff))
                    tail = sum(x**(j-D*stride) for x in b[2*K-1:]) / Q(K)
                    assert value <= tail
                    assert tail**16 <= Q(2)**(32-9*L)
                if k>1 and not kind:
                    assert A[J] < 1
                    assert 1/A[J] > Q(19,10)
    print("FLUX signed moment recurrences and inverse polynomials, 12 exact cases")


def make_q8():
    # Q8 as a signed basis 1,i,j,k. Central sign is the high bit.
    def mul(x,y):
        s, a = divmod(x,4)
        t, b = divmod(y,4)
        sign = s ^ t
        if not a or not b:
            return 4*sign + (a or b)
        if a==b:
            return 4*(1-sign)
        return 4*(sign ^ int((a,b) not in ((1,2),(2,3),(3,1)))) + (6-a-b)
    return [[mul(i,j) for j in range(8)] for i in range(8)]


def perm_table(n):
    group = list(permutations(range(n)))
    lookup = {a:i for i,a in enumerate(group)}
    return [[lookup[tuple(a[j] for j in b)] for b in group] for a in group]


def finite_group(table, name, expected):
    elems = range(len(table))
    inv = [row.index(0) for row in table]
    def mul(*xs):
        r = 0
        for x in xs:
            r = table[r][x]
        return r
    assert all(mul(i,j,k) == mul(i,mul(j,k)) for i,j,k in product(elems,repeat=3))
    def conj(x,y):
        return mul(x,y,inv[x])
    center = [i for i in elems if all(conj(j,i)==i for j in elems)]
    classes = Counter()
    quadruples = Counter()
    twists = {}
    pairs = list(combinations(range(4),2))
    for a in product(elems,repeat=4):
        eta = tuple(inv[mul(a[i],a[j],inv[a[i]],inv[a[j]])] for i,j in pairs)
        if any(h not in center for h in eta):
            continue
        twists.setdefault(eta, a)
        if any(eta):
            continue
        tri = min(tuple(conj(u,x) for x in a[1:]) for u in elems)
        classes[tri] += 1
        quad = min(tuple(conj(u,x) for x in a) for u in elems)
        quadruples[quad] += 1
    assert set(classes.values()) == {len(elems)}
    assert len(classes) == expected
    assert sum(quadruples.values()) == len(classes)*len(elems)
    for q, size in quadruples.items():
        stabilize = sum(all(conj(u,x)==x for x in q) for u in elems)
        assert size*stabilize == len(elems)
    print(name, "h_F =", len(classes), "N_F =", sum(classes.values()),
          "supported twist classes =",len(twists))
    return inv, mul, twists


def local_fill_q8():
    inv, mul, twists = finite_group(make_q8(), "Q8",92)
    assert len(twists)==36
    # Interacting H x Q8 Wilson test in H=SU(2), sample H links from Q8.
    # rho = H + F + H tensor F. The dimensions are 2, 2, 4.
    # A local group-valued defect crosses several period seams at once.
    pairs = list(combinations(range(4),2))
    origin = (0,0,0,0)
    changes = {(origin,0):1, (origin,1):2, ((-1,0,0,0),0):3,
               ((0,-1,0,0),1):5, ((0,0,0,-1),3):6}
    def shift(x,i):
        return tuple(v+int(j==i) for j,v in enumerate(x))
    def boundary(x,i,j):
        return ((x,i),(shift(x,i),j),(shift(x,j),i),(x,j))
    affected = [(x,i,j) for x in product(range(-2,2),repeat=4) for i,j in pairs
                if any(e in changes for e in boundary(x,i,j))]
    rng = random.Random(861217)
    H = {e:rng.randrange(8) for x,i,j in affected for e in boundary(x,i,j)}
    def loop(edges):
        a,b,c,d = edges
        return mul(a,b,inv[c],inv[d])
    def trace(h):
        return (2 if h==0 else -2 if h==4 else 0)
    def wilson(Hp,Fp):
        return 8 - trace(Hp)-trace(Fp)-trace(Hp)*trace(Fp)
    counter = 0
    for eta, a in twists.items():
        twist = dict(zip(pairs,eta))
        def gauge(v):
            return mul(*(inv[a[i]] for i in range(4) if v[i]<0))
        def finite_edge(e):
            v,i = e
            k = gauge(v)
            return mul(inv[k],changes.get(e,0),k,a[i] if v[i]==-1 else 0)
        for x,i,j in affected:
            face = boundary(x,i,j)
            ref = loop([changes.get(e,0) for e in face])
            new = loop([finite_edge(e) for e in face])
            if x[i]==x[j]==-1:
                new = mul(new,twist[i,j])
            assert new == mul(inv[gauge(x)],ref,gauge(x))
            Hp = loop([H[e] for e in face])
            assert wilson(Hp,ref) == wilson(Hp,new)
            counter += 1
    print("Q8 projective seam and joint Wilson local fill,",counter,"face comparisons")


def cochain_test():
    # Non-split Z2 -> Z4 -> Z2, explicit time slicing.
    # Non-canonical endpoint lifts, local exact repairs, and base-loop changes.
    random_source = random.Random(8612)
    n = (6,5,4,3)
    V = list(product(*(range(i) for i in n)))
    pairs = list(combinations(range(4),2))
    def shift(v,i):
        t = list(v)
        t[i] = (t[i]+1) % n[i]
        return tuple(t)
    def boundary(A,v,i,j):
        return (A[v,i]+A[shift(v,i),j]-A[shift(v,j),i]-A[v,j])%4
    def tube(B,t,i,y):
        v = list(y)
        v[0] = t
        total = 0
        for u in range(n[i]):
            v[i] = u
            total += B[tuple(v),0,i]
        return total % 4
    def period(A,t,i,y):
        v = list(y)
        v[0] = t
        return sum(A[tuple(v[:i]+[u]+v[i+1:]),i] for u in range(n[i])) % 4
    for trial in range(8):
        m = {(i,j):random_source.randrange(4) for i,j in pairs if i}
        h = {(t,i):random_source.randrange(4) for t in range(n[0]) for i in (1,2,3)}
        edge = {(v,i):2*random_source.randrange(2) for v in V for i in range(4)}
        local = {(v,i):2*random_source.randrange(2) if max(v)<=2 else 0
                 for v in V for i in range(4)}
        orig, repaired = {}, {}
        for v in V:
            for i,j in pairs:
                if i:
                    background = m[i,j]*int(v[i]==n[i]-1 and v[j]==n[j]-1)
                else:
                    background = h[v[0],j]*int(v[j]==n[j]-1)
                orig[v,i,j] = (background+boundary(edge,v,i,j))%4
                repaired[v,i,j] = (orig[v,i,j]+boundary(local,v,i,j))%4
                assert (repaired[v,i,j]-background)%2 == 0
        change = {(t,i):random_source.randrange(4) for t in range(n[0]) for i in (1,2,3)}
        a = {(v,i):(edge[v,i]+local[v,i]+
                    change[v[0],i]*int(v[i]==n[i]-1))%4
             for v in V for i in (1,2,3)}
        for i in (1,2,3):
            total = 0
            for t in range(n[0]):
                checks = set()
                for y in V:
                    if y[0] or y[i]:
                        continue
                    q = (tube(repaired,t,i,y)
                         - period(a,(t+1)%n[0],i,y)+period(a,t,i,y))%4
                    checks.add(q)
                assert len(checks)==1
                q, = checks
                assert (q-h[t,i]+change[(t+1)%n[0],i]-change[t,i])%4==0
                total += q
            assert (total-sum(h[t,i] for t in range(n[0])))%4==0
    print("Z4 nonsplit cochains, 8 tori, one-step phases on every parallel loop")


def center_sums():
    # Exact fourth roots represented by pairs of integers.
    roots = ((1,0),(0,1),(-1,0),(0,-1))
    def weighted(terms):
        re_part, im_part = 0, 0
        for multiplicity, phase in terms:
            a,b = roots[phase%4]
            re_part += multiplicity*a
            im_part += multiplicity*b
        assert im_part==0
        return re_part
    for c in (2,4):
        labels = list(product(range(c),repeat=3))
        for a,b in ((1,0),(1,1),(5,2),(9,7)):
            def val(v):
                return a**v.count(0)*b**(3-v.count(0))
            def z(m,e):
                return val(m)*val(e)
            def dot(m,e):
                return sum(i*j for i,j in zip(m,e))
            values = {v:val(v) for v in labels}
            FT = {h:weighted((values[e],-4*dot(e,h)//c) for e in labels)
                  for h in labels}
            assert min(FT.values())>=0
            for e in labels:
                assert weighted((FT[h],4*dot(e,h)//c) for h in labels)==c**3*values[e]
            for d in (1,2,4):
                if c%d:
                    continue
                step = c//d
                S = list(product(range(d),repeat=3))
                for angle in range(d):
                    direct = weighted((z(tuple(step*x for x in m),tuple(step*x for x in e)),
                                       -4*angle*dot(m,e)//d) for m in S for e in S)
                    diagonal = sum(val(tuple(step*x for x in m))*FT[h]
                                   for m in S for h in labels if
                                   all((x-angle*y)%d==0 for x,y in zip(h,m)))
                    assert c**3*direct == d**3*diagonal
                    assert val((0,0,0))*FT[(0,0,0)] <= diagonal
    print("Z2, Z4 electric Fourier inversion and 40 subgroup/phase sums")


def vector_kernel_tests():
    import numpy as np
    rng = np.random.default_rng(2026121301)
    for d in (1,2,3,4):
        for _ in range(16):
            n = 7
            w = rng.random((n,n))
            w = w + w.T
            # Self-adjoint K(x,y) with norm <= w(x,y).
            L = np.zeros((n*d,n*d),complex)
            for x in range(n):
                for y in range(x,n):
                    block = rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
                    if x==y:
                        block += block.conj().T
                    block *= w[x,y]/np.linalg.norm(block,ord=2)
                    L[x*d:(x+1)*d,y*d:(y+1)*d] = block
                    L[y*d:(y+1)*d,x*d:(x+1)*d] = block.conj().T
            K,T = L@L,w@w
            lam, vectors = np.linalg.eigh(K)
            lam,vectors = lam[::-1],vectors[:,::-1]
            mu = np.linalg.eigvalsh(T)[::-1]
            for r in (1,d+1,n*d):
                weights = np.sort(rng.random(r))[::-1]
                assert (weights@lam[:r])**2 <= (
                    mu[0]*weights.sum()*(weights@np.repeat(mu,d)[:r]))*(1+1e-10)
                F = (vectors[:,:r]*np.sqrt(weights)).reshape(n,d,r)
                P = []
                for mat in F:
                    A,B,C = np.linalg.svd(mat,full_matrices=False)
                    P.append((C.conj().T*B)@C)
                P = np.array(P).reshape(n,-1)
                eig = np.linalg.eigvalsh(P@P.conj().T)[::-1]
                target = np.pad(weights,(0,n*d-r)).reshape(n,d).sum(axis=1)
                assert np.all(np.cumsum(eig) <= np.cumsum(target)+1e-9)
                assert abs(eig.sum()-weights.sum()) < 1e-9
    print("KYFAN matrix-phase kernels, 192 weighted numerical comparisons")


def links():
    files = sorted(HERE.glob("*.md"))
    for doc in files:
        for target in re.findall(r"\]\(([^)\s]+)\)", doc.read_text()):
            if "://" not in target and not target.startswith("#"):
                assert (doc.parent/target.split("#")[0]).exists(), (doc,target)
    print("Local links checked in",len(files),"notes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--numpy",action="store_true",help="also test matrix kernels")
    args = parser.parse_args()
    constants()
    recurrence()
    finite_group(perm_table(2), "Z2",8)
    finite_group(perm_table(3), "S3",21)
    local_fill_q8()
    cochain_test()
    center_sums()
    if args.numpy:
        vector_kernel_tests()
    links()

"""Independent deterministic finite checks for MOS. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Mosaic227\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Mosaic227\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 54
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)






from collections import defaultdict
from itertools import permutations, combinations
from random import Random


def cross(i, j):
    a, b = i
    c, d = j
    return a < c < b < d or c < a < d < b


def width(menu):
    best = F(0)
    for h in range(max(j for i, j in menu)):
        keep = [(i, -j) for i, j in menu if i <= h < j]
        ends = {}
        for i, negj in sorted(keep):
            j = -negj
            k = max((w for t, w in ends.items() if t < j), default=F(0))
            ends[j] = max(ends.get(j, 0), k + 1 / menu[i, j])
        best = max([best, *ends.values()])
    return best


def cover_checks():
    # Independent maximum clique enumeration and weighted dynamic program.
    rng = Random(227)
    count = 0
    for m in range(2, 11):
        pool = list(combinations(range(m + 1), 2))
        for r in range(30):
            sets = rng.sample(pool, min(10, len(pool)))
            menu = {i: F(rng.randint(1, 5), rng.randint(1, 7)) for i in sets}
            x = max(sum(1 / menu[I] for I in c)
                    for size in range(1, len(menu) + 1)
                    for c in combinations(menu, size)
                    if all(cross(i, j) for i, j in combinations(c, 2)))
            assert x == width(menu)
            count += 1
    # An odd cycle of five crossing intervals needs 3 colours but has no triangles.
    C5 = [(0, 3), (2, 5), (4, 7), (6, 9), (1, 8)]
    assert all(sum(cross(i, j) for j in C5) == 2 for i in C5)
    assert width({i: F(1) for i in C5}) == 2
    print('MOS7 weighted crossing cliques', count, 'C5 ok')


def matmul(A, B):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*B)] for row in A]


def kernels(edges):
    K = {}
    for i in range(len(edges)):
        K[i, i + 1] = edges[i]
        for j in range(i + 2, len(edges) + 1):
            K[i, j] = matmul(K[i, j - 1], edges[j - 1])
    return K


def pays(A, x, y, perm):
    return math.prod(A[x[s]][y[t]] for s, t in enumerate(perm))


def ratios(A, x, y):
    P = list(permutations(range(len(x))))
    weights = [pays(A, x, y, g) for g in P]
    direct = weights[0]
    keep = sum(w for g, w in zip(P, weights) if g[0] == 0)
    return F(sum(weights), direct) - 1, F(sum(weights), keep) - 1


def perms(n, d=2):
    return list(product(range(d), repeat=n))


def pathweight(edges, path):
    return math.prod(pays(M, x, y, range(len(x)))
                     for M, x, y in zip(edges, path, path[1:]))


def ywall(x, s=0):
    return (x[s], tuple(sorted(x)))


def bridge():
    # MOS4, MOS6, MOS9, MOS22 directly as identities of outside tables.
    rng = Random(429)
    ncases = tables = marks = clique = 0
    for n, m in [(2, 4), (3, 3)]:
        loc = perms(n)
        for trial in range(3):
            edges = [[[rng.randint(1, 9) for _ in range(2)] for _ in range(2)]
                     for _ in range(m)]
            K = kernels(edges)
            labels = list(permutations(range(n)))
            Pairs = list(K)
            menu = {I: F(rng.randint(1, 6), rng.randint(1, 3)) for I in Pairs}
            B = width(menu)
            assert 1 <= n < 5
            cache = {(i,j,x,y): ratios(K[i,j], x, y)
                     for i,j in Pairs for x,y in product(loc, repeat=2)}
            tall = defaultdict(int)
            e0 = defaultdict(int)
            e1 = defaultdict(int)
            mark0 = defaultdict(int)
            mark1 = defaultdict(int)
            endings = defaultdict(int)
            end_fail = defaultdict(int)
            bad = defaultdict(int)
            sums = defaultdict(int)
            for x in product(loc, repeat=m + 1):
                p = pathweight(edges, x)
                direct = (x[0], x[-1])
                r = {I: cache[i,j,x[i],x[j]][0] for I in Pairs for i,j in [I]}
                t = {I: cache[i,j,x[i],x[j]][1] for I in Pairs for i,j in [I]}
                tall[direct] += p
                mark = (ywall(x[0]), ywall(x[-1]))
                endings[mark] += p
                if any(r[I] >= menu[I] for I in Pairs): bad[direct] += p
                if any(t[I] >= menu[I] for I in Pairs): end_fail[mark] += p
                weight = {}
                longest = {}
                for i,j in sorted(Pairs, key=lambda I: I[0]-I[1]):
                    I = (i,j)
                    D = F(1 + sum(sum(a) for a in x[:i+1]+x[j:]) % 4, 5)
                    prev = max((v for (a,b),v in longest.items() if a <= i and b >= j), default=0)
                    longest[I] = D + prev
                    weight[I] = min(D, max(0, 1 - prev))
                    if all(r[0,h] < 1 for h in range(1, m+1) if h <= i or h >= j):
                        sums[direct] += p * weight[I] * r[I] / menu[I]
                    left = tuple(map(ywall, x[:i+1]))
                    z = (I, left, tuple(map(ywall, x[j:])))
                    mark0[z] += p*t[I]
                    for s in range(1, n):
                        mark1[I, left, tuple(ywall(a, s) for a in x[j:])] += p
                    for g in labels[1:]:
                        ginv = tuple(g.index(s) for s in range(n))
                        a = F(pays(K[I],x[i],x[j],g),
                              pays(K[I],x[i],x[j],range(n)))
                        e0[I,g,x[:i+1],x[j:]] += p*a
                        tail = tuple(tuple(row[s] for s in ginv) for row in x[j:])
                        e1[I,g,x[:i+1],tail] += p
                ncases += 1
            assert e0 == e1 and mark0 == mark1
            tables += len(e0)
            marks += len(mark0)
            for (x,y), den in tall.items():
                r = cache[0,m,x,y][0]
                assert den == pays(K[0,m],x,y,range(n))
                assert bad[x,y] <= (1+B)*r*den
                assert sums[x,y] <= B*r*den
                k = (ywall(x), ywall(y))
                assert end_fail[k] <= (1+B) * cache[0,m,x,y][1] * endings[k]
                clique += 1
    print('MOS4 ordered outside tables', tables, 'MOS22 marked', marks,
          'paths', ncases, 'conditional bounds', clique)


def marked_counterexample():
    # Randomisation of untracked endpoint assignments must precede conditioning.
    def measure(A, B):
        start = (0, 1, 2)
        out = []
        for end in (start, (0,2,1)):
            hits = den = 0
            for mid in perms(3,3):
                p = pathweight([A,B], (start,mid,end))
                den += p
                if ratios(A, start, mid)[1] >= 1: hits += p
            assert den == pays(matmul(A,B), start, end, range(3))
            out.append((hits,den))
        h1,t1 = out[0]
        h2,t2 = out[1]
        return F(h1,t1), 2*ratios(matmul(A,B),start,start)[1], F(h1+h2,t1+t2)
    a = measure([[1,16,1],[1,16,16],[16,1,1]],[[1,16,1],[16,16,1],[1,1,16]])
    assert a == (F(11747,12771),F(284889,401491),F(773483,3613419))
    assert a[0] > a[1] >= a[2]
    for q in [100,200,1000,10000]:
        e = F(1,q)
        u,v,w = measure([[1,e**3,e**3],[e,1,e**3],[e,e**3,1]],
                        [[1,e,e],[e**3,e**3,1],[e**3,1,e**3]])
        assert u > 1-4*e and 5*e*e > v >= w
    cyclic=[[1,2,F(1,8)],[F(1,8),1,2],[2,F(1,8),1]]
    W=[pays(cyclic,(0,1,2),(0,1,2),g) for g in permutations(range(3))]
    assert sorted(W)==[F(1,512),F(1,4),F(1,4),F(1,4),1,8]
    print('MOS21 hidden correspondence controls',a)

def meshing():
    # Exact private-path graphs for an arbitrary crossing subfamily.
    count = 0
    for s in range(1,9):
        m = 2*s+2
        family = [(i,s+i) for i in range(1,s+1)]
        U = {seg:F(19+i,16+2*i) for i,seg in enumerate(family)}
        B = width(U)
        assert B == sum(1/u for u in U.values())
        for R in [F(1,2*s), F(2,s)]:
            for eps in [F(1,3),F(1,10),F(1,1000000)]:
                w = [(1-eps)*min(1,1/(R*B))/u for u in U.values()]
                V = s+3
                E = [[[F(0) for _ in range(V)] for _ in range(V)] for _ in range(m)]
                def link(a,b,w,v):
                    for i in range(a,b):
                        E[i][0 if i==a else v][0 if i==b-1 else v] += w if i==a else 1
                for i in range(m):
                    E[i][1][1] = 1
                    if i == s:
                        E[i][0][1] = E[i][1][0] = 1
                    else:
                        E[i][0][0] = 1
                for v,((a,b),cost) in enumerate(zip(family,w),2):
                    link(a,b,cost,v)
                link(0,m,1/R-sum(w),V-1)
                for i in range(m):
                    E[i]=[row[:V] for row in E[i]]
                def two(a,b):
                    inp = [[F(int(i==j)) for j in range(V)] for i in range(2)]
                    for e in E[a:b]:
                        inp=matmul(inp,e)
                    return [row[:2] for row in inp]
                assert two(0,m) == [[1/R,1],[1,1]]
                for (i,j), t in zip(family,w):
                    assert two(i,j) == [[t,1],[1,1]]
                    assert t*U[i,j]<1
                assert R*sum(w)==(1-eps)*min(1,R*B)
                count+=1
    print('MOS11 weighted exact incidence examples',count)


def finite_markov():
    # Conditional product chains with genuine endpoint caps.
    E = [[[2,7],[3,2]], [[8,1],[1,4]], [[4,5],[1,7]], [[3,1],[9,4]]]
    K = kernels(E)
    raw = {x:math.prod(M[a][b] for M,a,b in zip(E,x,x[1:]))
           for x in product(range(2),repeat=5)}
    Z = sum(raw.values())
    P = {x:F(w,Z) for x,w in raw.items()}
    L = {}
    for i,j in K:
        for a,b in product(range(2),repeat=2):
            cov=sum(w for y,w in raw.items() if y[i]==a and y[j]==b)
            s1=sum(w for y,w in raw.items() if y[i]==a)
            s2=sum(w for y,w in raw.items() if y[j]==b)
            L[i,j,a,b]=F(cov*Z,s1*s2)
    cases = moment = 0
    first,second,third,fourth=[defaultdict(int) for _ in range(4)]
    for x,y in product(P,repeat=2):
        w=P[x]*P[y]
        for i,j in [(1,2),(2,3),(1,3)]:
            tag=(i,j,x[:i+1],x[j:],y[:i+1])
            other=(i,j,x[:i+1],y[j:],y[:i+1])
            first[tag]+=w*L[i,j,y[i],x[j]]/L[i,j,x[i],x[j]]
            second[other]+=w
            t = ratios(K[i,j], (x[i],y[i]), (x[j],y[j]))[1]
            outside=(i,j,x[:i+1],x[j:],y[:i+1],y[j:])
            altered=(i,j,x[:i+1],y[j:],y[:i+1],x[j:])
            third[outside]+=w*t
            fourth[altered]+=w
            if i==1 and j==3:
                moment += w*t*L[0,4,x[0],x[4]]
            cases+=1
    assert first==second and third==fourth and moment==1
    print('MOS18,22 caps',cases,len(first),len(third),'tilted mean',moment)


def cubics():
    # For three marked roots and both end caps under arbitrary true kernels.
    rng = Random(5317)
    states=perms(3)
    n=0
    for _ in range(18):
        F0,A,G = [[[rng.randint(1,8) for j in range(2)] for i in range(2)] for _ in range(3)]
        Z=sum(map(sum,matmul(matmul(F0,A),G)))
        out=matmul(matmul(F0,A),G)
        for a,d in product(range(2),repeat=2):
            left=sum(out[a])
            right=sum(u[d] for u in out)
            weight=0
            for x,y in product(states,repeat=2):
                p=F0[a][x[0]]*G[y[0]][d]*A[x[0]][y[0]]
                for b,c in zip(x[1:],y[1:]):
                    p *= sum(z[b] for z in F0)*A[b][c]*sum(G[c])
                weight += p*ratios(A,x,y)[1]
            assert weight==2*left*right*Z
            n+=1
    print('MOS27 three roots and caps',n)


def cycles(g):
    z=set(range(len(g)))
    while z:
        a=min(z)
        c=[]
        while a in z:
            c.append(a)
            z.remove(a)
            a=g[a]
        if len(c)>1:
            yield tuple(c)


def circle():
    rng = Random(677)
    packed = inverse = 0
    for n in range(2,8):
        label=list(permutations(range(n)))
        ids=tuple(range(n))
        around=[g for g in label if g[0] and len(list(cycles(g)))==1]
        assert len(around)==sum(math.factorial(n-1)//math.factorial(n-l) for l in range(2,n+1))
        ds={g:sum(len(q)-1 for q in cycles(g)) for g in label}
        assert sum(F(1,n**d) for d in ds.values())==math.prod(1+F(i,n) for i in ids)
        for g in label:
            inv = tuple(g.index(i) for i in range(n))
            assert ds[g]==ds[inv]
            assert set(map(frozenset,cycles(g)))==set(map(frozenset,cycles(inv)))
            inverse+=1
        for _ in range(6):
            A=[[rng.randint(1,24) for i in ids] for j in ids]
            score=[rng.randint(-8,12) for i in ids]
            tot={g:pays(A,ids,ids,g) for g in label}
            hit=sum(v for g,v in tot.items() if g[0]==0)
            assert (sum(tot.values())-hit)*tot[ids]<=hit*sum(tot[g] for g in around)
            masses=defaultdict(int)
            for g in label:
                active=list(ids)
                profit=F(0)
                for C in cycles(g):
                    j=sum(score[i] for i in C)
                    a=F((len(C)-1)*j,2*len(C))
                    if a>0:
                        profit+=a
                        for i in C: active[i]=g[i]
                assert sum(score[i] for i in ids if g[i]!=i) <= 4*profit
                masses[tuple(active)] += tot[g]
                packed+=1
            assert all(w*tot[ids]<=tot[g]*sum(tot.values()) for g,w in masses.items())
    print('MOS35 cycle exponents',inverse,'MOS36 deletions',packed)


def factorial():
    nsum=0
    for n in range(2,61):
        for a in range(1,n+1):
            assert F(math.comb(n,a))<=F(3*n,a)**a
            for v in [0,a-1,a,n]:
                assert math.factorial(a)*math.comb(v,a)>=max(0,v-a+1)**a
                nsum+=1
    print('MOS26 factorial moment bounds',nsum)


def calibrated():
    rng=np.random.default_rng(228881)
    trials=0
    maxradius=0
    for dim in range(2,8):
        for _ in range(12):
            # Real Gram-positive boundaries, not assuming that M is symmetric.
            m,a,b=[np.exp(rng.normal(0,.76,(dim,dim))) for _ in range(3)]
            G=a@a.T
            H=b@b.T
            p=m*(G@m@H)
            p/=p.sum()
            right=p.sum(0)
            left=p.sum(1)
            I=p/(left[:,None]*right[None,:])
            T=(((p*np.sqrt(I)/m).T/right[:,None])@m)*right[None,:]
            w,V=np.linalg.eig(T)
            i=np.argmax(w.real)
            radius=w[i].real
            maxradius=max(radius,maxradius)
            col=np.abs(V[:,i].real)
            assert radius<=1+1.e-10 and col.min()>0
            s=m*col[None,:]/(m@(col*right))[:,None]
            close(np.sum(p*np.sqrt(I)/s),radius)
            # Direct bridge likelihood, all rival suffixes, nontrivial column weights.
            B,C,D = [np.exp(rng.normal(0,.76,(dim,dim))) for _ in range(3)]
            BC=B@C
            M=BC@D
            for i in range(dim):
                for j in range(dim):
                    probs=BC[i]*D[:,j]/M[i,j]
                    close(probs.sum(),1)
                    close((probs/D[:,j])@(D*col[None,:])/col[j],M[i]*col/(M[i,j]*col[j]))
            trials+=1
    print('MOS30-32 real Gram controls',trials,'max radius %.10f'%maxradius)



def parked_circuits():
    # Cost on nontrivial cycles only, and the saturated sparse alphabet.
    rng=Random(8014)
    nc=nb=no=0
    for n in range(2,8):
        labels=list(permutations(range(n)))
        for _ in range(7):
            left=[rng.randrange(1+n//2) for _ in range(n)]
            right=[rng.randrange(1+n//2) for _ in range(n)]
            occ=max(right.count(x) for x in right)
            mult=[sum(left[s]==right[t] for s,t in enumerate(p)) for p in labels]
            a=rng.randrange(2,80)
            for j in range(n+1):
                assert sum(math.comb(x,j) for x in mult)*math.factorial(j)<=occ**j*math.factorial(n)
                nc+=1
            for tt in (2,3):
                assert sum((a*tt)**x for x in mult) <= sum(
                    F((occ*(a*tt-1))**j, math.factorial(j))*math.factorial(n) for j in range(n+1))
                nb+=1
    for k in range(2,25):
        # d=2^(2k), log d comparable to k.
        d=4**k
        a=2**k*k**2
        n=2**k*k**4
        D=d**8
        S=d*(a*a+d-1)
        C=(d*(a+d-1))**2-2*d*(a+d-1)**2+S
        b2=F((d*(a+d-1)**2-S)**2,S*S*(D-1))
        c=F(C,S*(D-1))
        assert b2 <= F(d*d,D-1) and c<=F(d*d,D-1)
        assert c>b2>0
        assert n*(2*b2+c*c) <= F(10*n,d**6)
        cost=F(6*a,n)+F(math.comb(n,3),d*d)
        assert cost <= F(6,k*k)+F(k**12,6*2**k)
        no+=1
    print('MOS39 match counts',nc,nb,'MOS40 orbit bounds',no)


def axial():
    # t-axis transfer has rank one. The two diagonal paths need not give a Gram.
    from itertools import permutations
    v=np.array([[[3,1],[1,3]],[[1,3],[3,1]]],dtype=np.int64)
    t=np.einsum('fij,gkl->ikjlfg',v,v).reshape(4,4,2,2)
    h=np.einsum('ijfg,klfg->ikjl',t,t).reshape(16,16)
    w=np.einsum('ijfg,ijhk->fhgk',t,t).reshape(4,4)
    assert (h**2).sum()==(w**2).sum()
    assert np.array_equal(w*w[0,0],np.outer(w[:,0],w[0,:]))
    a=t.transpose(2,1,0,3).reshape(8,8)
    c=np.einsum('ij,kl->ilkj',a,a).reshape(64,64)
    assert np.array_equal(c,c.T)
    assert np.any(np.outer(np.diag(c),np.diag(c))<c*c)
    for x,y,f,g in product(range(4),range(4),range(2),range(2)):
        for r,s,b,d in product(range(4),range(4),range(2),range(2)):
            assert t[x,y,f,g]*t[r,s,b,d]==c[(4*f+y)*8+2*r+d,(4*b+s)*8+2*x+g]
    # coefficientwise bounds with a symbolic fugacity
    rng=Random(888)
    count=0
    for n in range(2,8):
        f=math.factorial(n)
        for _ in range(4):
            B=[[rng.randrange(15) for j in range(n)] for i in range(n)]
            total=sum(map(sum,B))
            p=[0]*(n+1)
            for g in permutations(range(n)):
                c=[1]
                for i,j in enumerate(g):
                    c=[a+B[i][j]*b for a,b in zip(c+[0],[0]+c)]
                for k,val in enumerate(c):
                    p[k]+=val
            for k,val in enumerate(p):
                assert math.factorial(k)*val<=math.factorial(n-k)*total**k
                assert f*3**k>=math.factorial(n-k)*n**k
                count+=1
    print('MOS42-45: 4096 folded cells, negative principal minor, coefficients',count)


def lifted():
    from itertools import permutations
    for D in [3,4]:
        M0=np.zeros((D,D))
        M0[0,0]=M0[1,1]=7
        M0[0,1]=M0[1,0]=1
        ps=[np.eye(D)[list(g)] for g in permutations(range(D))]
        S0=sum(np.kron(g,g) for g in ps)/len(ps)
        S=S0@np.kron(M0,M0)@S0
        for e in [0.1,0.03,0.01]:
            U=(1-e)*S+e*np.eye(D*D)
            d=np.linalg.eigvalsh(U)
            assert d.min()>0
            z,eig=np.linalg.eigh(U)
            logr=(eig*np.log(z))@eig.T
            assert np.min(logr+100*np.eye(D**2))>0
            for p in [.03,.1,.5,1.,1.25]:
                assert np.min((eig*z**p)@eig.T)>0
    print('MOS40 sparse perturbation: 6 real log matrices, 30 powers')


if __name__ == '__main__':
    cover_checks()
    bridge()
    marked_counterexample()
    meshing()
    finite_markov()
    cubics()
    circle()
    factorial()
    calibrated()
    parked_circuits()
    lifted()
    axial()
    if '--lean' in sys.argv:
        lean()

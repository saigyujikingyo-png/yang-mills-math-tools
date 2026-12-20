"""Exact finite audits for ESP. Uses only Python's standard library and the existing Lean cache."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess

HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def manuscript():
    src = (HERE / 'README.md').read_text()
    labels = re.findall(r'\\tag\{ESP([0-9]+)\}', src)
    assert labels == [str(i) for i in range(1, 72)], labels
    refs = re.findall(r'\]\(([^()]+)\)', src)
    for ref in refs:
        assert ref.startswith(('../', './')) and (HERE / ref).is_file(), ref
    assert src.count(r'\[') == src.count(r'\]') >= len(labels)
    assert src.count(r'\(') == src.count(r'\)')
    return len(labels), len(refs)


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs), 'Read-only Mathlib cache needed'
    target = HERE / 'Audit.lean'
    src = target.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 124
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    result = subprocess.run(['elan', 'run', release, 'lean', '-j1',
                            '-DwarningAsError=true', str(target)],
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    output = re.findall(r"'Spine195\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    output += [(name, '') for name in re.findall(
        r"'Spine195\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in output) == sorted(names)
    for name, deps in output:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'warnings fatal, single thread, standard axioms only')


def normalize(w):
    n = sum(w.values())
    return {x: F(v,n) for x,v in w.items()}


def marginal(w, key):
    p = defaultdict(F)
    for x,v in w.items():
        p[key(x)] += v
    return p


def mass(w, event):
    return sum((w[x] for x in event), F(0))


def dist(p, q):
    return sum(abs(p[x]-q[x]) for x in p)/2


def subsets(items):
    return (s for j in range(len(items)+1) for s in combinations(items, j))


def slots_and_gram():
    # Centres in mirror time, measured modulo 48a.
    geom = gram = 0
    for w in range(2, 102):
        a = w+1
        T = 48*a
        for s,t in product((0,2*a),repeat=2):
            for x,y in ((s,t),(0,t),(s,0),(0,0)):
                slots = [12*a+x,8*a,-4*a-y,-8*a]
                gaps = [min((i-j)%T,(j-i)%T)-w for i,j in combinations(slots,2)]
                assert min(gaps) >= a
                assert max(slots)+w < T/2 and min(slots)-w > -T/2
                geom += 1
    # 3 states, positive symmetric heat with two equal eigenvalues; no Wilson claim.
    rng = Random(195)
    S = range(3)
    for w in (2,5):
        a = w+1
        W = lambda t,x,y: F(x==y) + ((F(8,7)**t)-1)/3
        for _ in range(22):
            f = {(x,y): F(rng.randrange(-8,9),8) for x,y in product(S,repeat=2)}
            h = {}
            for t,x,y in product((0,2*a), S, S):
                h[t,x,y] = sum(W(8*a,x,z)*W(t,z,u)*W(16*a-t,u,y)*f[u,z]
                               for u,z in product(S,repeat=2))
            M = lambda s,t: sum(h[s,x,y]*h[t,x,y] for x,y in product(S,repeat=2))
            sq = sum((h[0,x,y]-h[2*a,x,y])**2 for x,y in product(S,repeat=2))
            assert sq == M(0,0)-M(0,2*a)-M(2*a,0)+M(2*a,2*a)
            assert sum((h[0,x,x]-h[2*a,x,x])**2 for x in S) <= sq
            assert sq <= 4*max(abs(M(s,t)-M(0,0)) for s,t in product((0,2*a),repeat=2))
            gram += 1
    return geom, gram


def common_event():
    # Exhaust the common event supremum on small tables. Each row may have
    # a different large-density event, including rows with very small marginals.
    rng = Random(701)
    cells = tuple(product(BITS, range(3)))
    events = list(subsets(cells))
    count = clipped = head = 0
    for trial in range(18):
        indices = tuple(range(4))
        laws, left, right, ind = [], [], [], []
        for i in indices:
            p = normalize({x: 2**rng.randrange(13) for x in cells})
            l = marginal(p,lambda x:x[0])
            r = marginal(p,lambda x:x[1])
            laws.append(p)
            left.append(l)
            right.append(r)
            ind.append({(x,y):l[x]*r[y] for x,y in cells})
        B = max(sum((mass(p,E)-mass(m,E))**2 for p,m in zip(laws,ind)) for E in events)
        prior = normalize({i:rng.randrange(1,20) for i in indices})
        prior_sq = sum(a*a for a in prior.values())
        for J in subsets(indices):
            if not J:
                continue
            k = len(J)
            l = {x:sum(left[i][x] for i in J)/k for x in BITS}
            r = {x:sum(right[i][x] for i in J)/k for x in range(3)}
            prod = {(x,y):l[x]*r[y] for x,y in cells}
            avg_ind = {x:sum(ind[i][x] for i in J)/k for x in cells}
            assert all(avg_ind[x] <= k*prod[x] for x in cells)
            for tau,L in product((F(5,4),F(2),F(5),F(11)),(F(1),F(2),F(4))):
                high, E = {}, set()
                for i in indices:
                    hit = {x for x in cells if laws[i][x] > tau*ind[i][x]}
                    high[i] = mass(laws[i],hit)
                    if i not in J:
                        continue
                    kept = {(x,y) for x,y in hit
                            if l[x]<=L*left[i][x] and r[y]<=L*right[i][y]}
                    clipped += int(hit!=kept)
                    assert mass(laws[i],hit-kept) <= 2/L
                    assert mass(prod,kept) <= L*L*mass(ind[i],kept) <= L*L/tau
                    E.update(kept)
                drift = sum(mass(laws[i],E)-mass(ind[i],E) for i in J)
                assert drift**2 <= k*B
                assert mass(avg_ind,E) <= k*mass(prod,E) <= (k*L)**2/tau
                diff = sum(high[i] for i in J)/k - 2/L - (k*L)**2/tau
                assert max(F(0),diff)**2 <= B/k
                if set(J)==set(sorted(indices,key=high.get,reverse=True)[:k]):
                    avg = sum(high[i] for i in J)/k
                    assert mass(prior,J)**2 <= k*prior_sq
                    assert sum(prior[i]*high[i] for i in indices) <= mass(prior,J)+avg
                    head += 1
                count += 1
    assert clipped > 100 and head > 100
    # Omitting the two clips allows a rare event for row 0 to be common in row 1.
    eps = F(1,10**6)
    p = {(0,0):eps,(0,1):eps,(1,0):eps,(1,1):1-3*eps}
    q = {(i,j):p[1-i,1-j] for i,j in product(BITS,repeat=2)}
    assert p[0,0]/(2*eps)**2 > 100000 and q[0,0]>F(9,10)
    assert (1-2*eps)**2/2 > F(2,5) and F(1,2)>4*(2*eps)
    return count, clipped, head


def characters():
    count = 0
    for n in range(1,5):
        m = 2**n
        chi = lambda i,x: (-1)**((i&x).bit_count())
        for i,j in product(range(1,m),repeat=2):
            assert sum(chi(i,x^y)*chi(j,x^y) for x,y in product(range(m),repeat=2)) == (i==j)*m*m
            count += 1
        for i in range(1,m):
            assert all(sum(chi(i,x^y) for y in range(m))==0 for x in range(m))
    return count


def groups():
    # D has two coordinates. Its first coordinate d controls *all* Y blocks
    # through one shared noise flag, so conditional block independence fails.
    tested = tail = trial = nonprod = restricted = 0
    for b,l in ((1,3),(2,2),(3,1)):
        paths = list(product(BITS,repeat=b*l))
        blocks = list(product(BITS,repeat=b))
        for bias in (F(3,5),F(4,5)):
            p = {x:bias**sum(x)*(1-bias)**(len(x)-sum(x)) for x in paths}
            q = {x:p[tuple(1-i for i in x)] for x in paths}
            eps = min(p.values())/2
            law = [{d:(row[d]-eps/len(paths))/(1-eps) for d in paths} for row in (p,q)]
            assert all(min(a.values())>0 and sum(a.values())==1 for a in law)
            block = lambda x,j:x[j*b:(j+1)*b]
            eta = [[marginal(p0,lambda x:block(x,j)) for j in range(l)] for p0 in (p,q)]
            k = lambda d,x:(1-eps)*(x==d)+eps/len(paths)
            part = lambda d,y:(1-eps)*(block(d,0)==y)+eps/len(blocks)
            assert dist(eta[0][0],eta[1][0]) >= 2*bias-1
            overlap = sum(math.sqrt(float(eta[0][0][y]*eta[1][0][y])) for y in blocks)
            assert overlap <= (1-(float(2*bias-1))**2)**(b/2)+1e-13
            for x in paths:
                assert sum(law[0][d]*k(d,x) for d in paths)==p[x]
            for weights in ((F(1),F(1)),(F(1,3),F(4,5)),(F(2,3),F(1,4))):
                # Fold the independent second coordinate of D into the two finite measures.
                mu = [{d:w*r[d] for d in paths} for w,r in zip(weights,law)]
                diff = {d:mu[0][d]-mu[1][d] for d in paths}
                V = F(0)
                gram = F(0)
                for y in blocks:
                    vals = {d:part(d,y) for d in paths}
                    levels = sorted(set(vals.values())|{F(0)})
                    V += sum((v-u)*sum(diff[d] for d in paths if vals[d]>=v)**2
                             for u,v in zip(levels,levels[1:]))
                    gram += sum(diff[d]*diff[e]*min(vals[d],vals[e]) for d,e in product(paths,repeat=2))
                assert V==gram and V>=0
                target = sum(abs(weights[0]*eta[0][0][y]-weights[1]*eta[1][0][y]) for y in blocks)
                assert target >= (2*bias-1)*sum(weights)/2
                for L in (F(1),F(2),F(5),F(17)):
                    rem = [sum(mu[i][d]*part(d,y) for d,y in product(paths,blocks)
                              if part(d,y)>L*eta[i][0][y]) for i in BITS]
                    assert max(F(0),target-sum(rem))**2<=2*L*V
                    if weights[0]==weights[1]==1:
                        assert rem[0]==rem[1]
                        assert 2*max(F(0),dist(eta[0][0],eta[1][0])-rem[0])**2<=L*V
                        tail += 1
                    else:
                        restricted += 1
                    tested += len(blocks)
            for d in paths:
                ratios = []
                for x in paths:
                    a = [(1-eps)*(block(d,j)==block(x,j))+eps/len(blocks) for j in range(l)]
                    exact = [eta[0][j][block(x,j)] for j in range(l)]
                    assert math.prod(exact)==p[x]
                    nonprod += int(math.prod(a)!=k(d,x))
                    u = math.prod((v+w)/2 for v,w in zip(a,exact))
                    ratios.append(k(d,x)*u/k(d,x))
                    for L in (F(1),F(2),F(4),F(8)):
                        n = sum(v>L*w for v,w in zip(a,exact))
                        assert u*(2**l) >= p[x]*L**n
                        trial += 1
                assert sum(ratios)==1
    assert nonprod>0
    return tested,tail,restricted,trial,nonprod


def count_bands():
    cases = 0
    for m,p,j in product(range(3,24),range(1,6),range(17)):
        q = F(j,16)
        theta = 1-(1-q)**p
        v = theta**4
        mu = m*v
        prob = (1-(1-v)**m-m*v*(1-v)**(m-1))**2
        assert prob >= (mu/(3+mu))**4
        if mu>=2:
            assert 1-prob<=8/mu
        assert (1-theta)*(1+p*q)<=1
        if theta<=F(1,2):
            assert p*q<=2*theta
        cases += 1
    return cases


def bayes():
    # Binary B, two central walls, Y, end caps. The chamber sees wall 1 and B.
    rng = Random(1942)
    cases = 0
    for _ in range(18):
        law = normalize({w:rng.randrange(1,14) for w in product(BITS,repeat=3)})
        y0 = {w:F(rng.randrange(1,10),10) for w in product(BITS,repeat=2)}
        f0 = {w:F(rng.randrange(1,10),10) for w in product(BITS,repeat=4)}
        joint = {}
        for (x,u,v),a in law.items():
            for y,f in product(BITS,repeat=2):
                k = y0[x,u]
                z = f0[x,u,v,y]
                joint[x,u,v,y,f] = a*(k if y else 1-k)*(z if f else 1-z)
        assert sum(joint.values())==1
        cache = {}
        def prob(t,w):
            ids = tuple(t)
            if ids not in cache:
                cache[ids] = marginal(joint,lambda z:tuple(z[i] for i in ids))
            return cache[ids][tuple(w[i] for i in ids)]
        def ratio(i,j,s,w):
            return prob(s+i+j,w)*prob(s,w)/(prob(s+i,w)*prob(s+j,w))
        X,U,V,Y,G,Z=(0,),(1,),(2,),(3,),(4,),()
        for w in joint:
            J = ratio(U+V,X,Z,w)
            h2 = ratio(Y,X+V,Z,w)
            b0 = ratio(Y,X,Z,w)
            L = ratio(U,V,Z,w)
            J1,J2 = ratio(U,X,Z,w),ratio(V,X,Z,w)
            assert ratio(U,V,X+Y,w)==J*L*b0/(J1*J2*h2)
            assert ratio(U+V,X,G,w)==J*ratio(U+V,G,X,w)/ratio(U+V,G,Z,w)
            cases += 1
    return cases


def separation():
    # Plane times two spectator circles. Collapsing each spectator direction
    # to a self-edge is the projection of the full plaquette incidence graph.
    counts = [0,0,0,0]
    for h in (2,3,4):
        lo,hi = 0,18
        dirs = range(4)
        def move(site,mu):
            t,x = site
            return t+int(mu==0),x+int(mu==1)
        sites = list(product(range(-1,2*h+2),range(-1,hi+2)))
        edges = {(z,k) for z in sites for k in dirs if move(z,k) in sites}
        faces = []
        for z in sites:
            for a,b in combinations(dirs,2):
                face = {(z,a),(z,b),(move(z,a),b),(move(z,b),a)}
                if face <= edges:
                    faces.append(face)
        def horizontal(t,l,r):
            return {(z,k) for z,k in edges if k!=0 and z[0]==t and l<=z[1] and move(z,k)[1]<=r}
        def vertical(x,l,r):
            return {(z,k) for z,k in edges if k!=1 and z[1]==x and l<=z[0] and move(z,k)[0]<=r}
        def outside(t):
            return horizontal(t,lo,6)|horizontal(t,12,hi)
        mid = horizontal(h,lo,hi)-outside(h)
        boundary = vertical(lo,0,2*h)|vertical(hi,0,2*h)
        cap = horizontal(0,lo,hi)|horizontal(2*h,lo,hi)
        def blocked(fixed):
            unseen = set(edges)-fixed
            links = defaultdict(set)
            for face in faces:
                free = face&unseen
                for x in free:
                    links[x].update(free)
            todo = list(mid-fixed)
            while todo:
                x = todo.pop()
                if x in boundary:
                    return False
                for y in links[x]&unseen:
                    todo.append(y)
                    unseen.remove(y)
            return True
        for u,v in ((1,4),(4,1),(2,5),(5,2)):
            for x,y in ((13,16),(16,13),(14,17),(17,14)):
                cuts = vertical(u,0,h)|vertical(v,h,2*h)|vertical(x,0,h)|vertical(y,h,2*h)
                given = outside(h)|cuts|cap
                assert blocked(given)
                counts[0] += 1
                for j,bad in enumerate((
                        outside(h)|cuts|outside(0)|outside(2*h),
                        outside(h)|cap|{e for e in cuts if e[1]!=0},
                        cuts|cap),1):
                    assert not blocked(bad)
                    counts[j] += 1
    return tuple(counts)


def disclosure():
    # Exact iid products with a single shared row and a Bayesian prefix predictor.
    rng = Random(476)
    cases = moments = prefixes = 0
    for n in (2,3,4):
        I = range(n)
        pairs = list(product(BITS,repeat=2))
        pi = normalize({i:i+1 for i in I})
        kernel = {(d,a):F(rng.randrange(1,20),20) for d,a in pairs}
        alphas = [normalize({w:rng.randrange(1,40) for w in pairs}) for _ in I]
        pv = lambda d,a,v:kernel[d,a] if v else 1-kernel[d,a]
        rows = [{(d,v):sum(alpha[d,a]*pv(d,a,v) for a in BITS) for d,v in pairs}
                for alpha in alphas]
        walls = [marginal(row,lambda z:z[0]) for row in rows]
        def mixture(prefix):
            w = normalize({i:pi[i]*math.prod(rows[i][x] for x in prefix) for i in I})
            qdv = {x:sum(w[i]*rows[i][x] for i in I) for x in pairs}
            qd = marginal(qdv,lambda z:z[0])
            return qdv,qd
        pred = {h:mixture(h) for j in range(4) for h in product(pairs,repeat=j)}
        for i in I:
            for h,(qdv,qd) in pred.items():
                for d,a,v in product(BITS,repeat=3):
                    k = pv(d,a,v)
                    match = rows[i][d,v]/walls[i][d]
                    forecast = qdv[d,v]/qd[d]
                    if k/forecast>=F(3,2) and k/match<F(5,4):
                        assert match/forecast>F(6,5)
                    prefixes += 1
            for j in range(1,5):
                expectation = F(0)
                for h in product(pairs,repeat=j):
                    p = math.prod(rows[i][x] for x in h)
                    q = sum(pi[l]*math.prod(rows[l][x] for x in h) for l in I)
                    quot = cost = F(1)
                    for t,(d,v) in enumerate(h):
                        qdv,qd = pred[h[:t]]
                        rw = walls[i][d]/qd[d]
                        rv = (rows[i][d,v]/walls[i][d])/(qdv[d,v]/qd[d])
                        quot *= rw*rv
                        cost *= max(1,1/rw)*max(1,1/rv)
                    assert quot==p/q and quot<=1/pi[i] and quot*cost>=1
                    expectation += p*cost
                    cases += 1
                assert expectation<=4**j
                moments += 1
    return cases,moments,prefixes


def holes():
    # Independent checks of all erasure geometries, both Bayes switches,
    # and empirical crossed partition functions, including asymmetric rows.
    counts = [0]*5
    rng = Random(211)
    for n in range(3,8):
        ids = tuple(range(n))
        cells = tuple(product(BITS,repeat=n))
        for structured in (True,False):
            if structured:
                p = {z:F(9+8*(-1)**sum(z),9*2**n) for z in cells}
            else:
                p = normalize({z:rng.randrange(1,51) for z in cells})
            assert min(p.values())>0 and sum(p.values())==1
            table = {s:marginal(p,lambda z:tuple(z[i] for i in s)) for s in subsets(ids)}
            def prob(z,s):
                s = tuple(sorted(s))
                return table[s][tuple(z[i] for i in s)]
            def ratio(z,a,b,S):
                S = tuple(S)
                return prob(z,S+(a,b))*prob(z,S)/(prob(z,S+(a,))*prob(z,S+(b,)))
            def rest(*ij):
                return tuple(i for i in ids if i not in ij)
            for z in cells:
                base = ratio(z,0,n-1,rest(0,n-1))
                for b in range(1,n-1):
                    u = rest(0,b,n-1)
                    assert ratio(z,0,b,rest(0,b))==base*ratio(z,0,b,u)/ratio(z,0,n-1,u)
                    counts[0] += 1
                for a,b in combinations(ids,2):
                    cond = rest(a,b)
                    R = ratio(z,a,b,cond)
                    if structured:
                        assert R==base and R==F(9+8*(-1)**sum(z),9)
                        for s in subsets(cond):
                            if any(j not in s for j in range(a+1,b)):
                                assert ratio(z,a,b,s)==1
                                counts[1] += 1
                    if a:
                        u = rest(0,a,b)
                        assert R==ratio(z,0,b,rest(0,b))*ratio(z,a,b,u)/ratio(z,0,b,u)
                        counts[2] += 1
                    def q(i,j):
                        v = list(z)
                        v[a],v[b]=i,j
                        return p[tuple(v)]/prob(z,cond)
                    joint = {(i,j):q(i,j) for i,j in product(BITS,repeat=2)}
                    assert sum(joint.values())==1
                    x,y = z[a],z[b]
                    inv = sum(joint[i,j]*(joint[x,j]*joint[i,y])/(joint[x,y]*joint[i,j])
                              for i,j in product(BITS,repeat=2))
                    assert inv*R==1
                    counts[3] += 1
                    marg = marginal(joint,lambda w:w[1])
                    assert sum(marg[v]*(joint[x,v]/(sum(joint[x,k] for k in BITS)*marg[v]))
                               for v in BITS)==1
                    counts[4] += 1
    return tuple(counts)


def chain():
    # Likelihood ratios from exact nonstationary paths. The last coordinate
    # is the selected table row. Duplicate terminal values are allowed.
    cases = stopped = post = sums = 0
    rng = Random(234)
    for L in range(2,6):
        for t in range(7):
            n = 2+t%3
            rows = tuple(rng.randrange(3) for _ in range(n))
            inner = [{u:normalize({v:rng.randrange(1,7)+(u==v)*30 for v in BITS})
                      for u in range(3)} for _ in range(L)]
            law = {}
            for pre in product(BITS,repeat=L):
                for j,u in enumerate(rows):
                    path = pre+(u,)
                    law[pre+(j,)] = math.prod(inner[k][path[k+1]][path[k]] for k in range(L))/n
            assert sum(law.values())==1 and min(law.values())>0
            edge = [marginal(law,lambda z:(z[k],z[-1])) for k in range(L)]
            single = [marginal(law,lambda z:z[k]) for k in range(L)]
            R = lambda k,x,j:n*edge[k][x,j]/single[k][x]
            pick = {x:max(range(n),key=lambda j:R(0,x,j)) for x in BITS}
            error = sum(w for z,w in law.items() if z[-1]!=pick[z[0]])
            terminal = defaultdict(F)
            colour = defaultdict(F)
            for z,w in law.items():
                j = z[-1]
                vals = [R(k,z[k],j) for k in range(L)]
                terminal[vals[0]/min(vals)] += w
                colour[min(vals)/n] += w
                cases += 1
            for cut in sorted(terminal):
                assert cut*sum(p for x,p in terminal.items() if x>=cut)<=1
                stopped += 1
            for cut in sorted(colour):
                if cut<1:
                    assert sum(p for x,p in colour.items() if x<=cut) <= error*(1+1/(1-cut))
                    post += 1
            for k in range(L-1):
                sig = marginal(law,lambda z:(z[:k+1],z[-1]))
                tilted = defaultdict(F)
                for z,w in law.items():
                    j = z[-1]
                    tilted[z[:k+1],j] += w*R(0,z[0],j)/R(k+1,z[k+1],j)
                for (pre,j),w in sig.items():
                    assert tilted[pre,j]==w*R(0,pre[0],j)/R(k,pre[-1],j)
                    sums += 1
    return cases,stopped,post,sums


def arms():
    # A full bridge with two different cap laws and a nonproduct exterior.
    # One or two slots on each side, including the single-arm alternatives.
    rng = Random(602)
    caps = ({0:F(1,7),1:F(6,7)},{0:F(4,5),1:F(1,5)})
    V,LL,RR = (0,),(1,2),(3,4)
    ids = V+LL+RR
    cells = tuple(product(BITS,repeat=5))
    def take(z,S):
        return tuple(z[i] for i in S)
    left,right = ({x:F(rng.randrange(1,26)) for x in product(BITS,repeat=3)}
                  for _ in BITS)
    ext = [{x:F(rng.randrange(1,31)) for x in product(BITS,repeat=4)} for _ in BITS]
    def arm(z,v):
        return left[v,z[1],z[2]]*right[v,z[3],z[4]]
    def kernel(z,v):
        return arm(z,v)/sum(arm(z,u) for u in BITS)
    bridge = [normalize({z:ext[c][z[1:]]*arm(z,z[0]) for z in cells}) for c in BITS]
    raw = [{z:sum(cp[c]*bridge[c][z] for c in BITS) for z in cells} for cp in caps]
    graphs = [0]*5
    for c,p in enumerate(bridge):
        tab = {S:marginal(p,lambda z:take(z,S)) for S in subsets(ids)}
        def at(z,S):
            S = tuple(sorted(S))
            return tab[S][take(z,S)]
        def rat(z,S,J,K):
            return at(z,S+J+K)*at(z,S)/(at(z,S+J)*at(z,S+K))
        for cp,mix in zip(caps,raw):
            for S in subsets(ids):
                t = marginal(mix,lambda z:take(z,S))
                for x,b in tab[S].items():
                    joint = cp[c]*b
                    assert joint/(cp[c]*t[x])==b/t[x]
                    graphs[0] += 1
        for l,r in product(subsets(LL),subsets(RR)):
            G = l+r
            if not G:
                continue
            S = tuple(i for i in LL+RR if i not in G)
            for z in cells:
                v = z[0]
                I = rat(z,S,V,G)
                assert kernel(z,v)==p[z]/at(z,LL+RR)
                assert I==kernel(z,v)*at(z,S)/at(z,V+S)
                replicas = {y:w/at(z,S) for y,w in p.items() if take(z,S)==take(y,S)}
                assert sum(replicas.values())==1
                assert sum(w*kernel(y,v)/kernel(z,v) for y,w in replicas.items())*I==1
                graphs[1] += 1
                inv = F(0)
                for y,w in replicas.items():
                    u = y[0]
                    lm,rm = take(z,LL),take(z,RR)
                    l2,r2 = take(y,LL),take(y,RR)
                    CL = left[(v,)+lm]*left[(u,)+l2]/(left[(u,)+lm]*left[(v,)+l2])
                    CR = right[(v,)+rm]*right[(u,)+r2]/(right[(u,)+rm]*right[(v,)+r2])
                    jointCross = p[z]*p[y]/(p[(u,)+z[1:]]*p[(v,)+y[1:]])
                    assert jointCross==CL*CR
                    if not l or not r:
                        assert CL==1 or CR==1
                        graphs[2] += 1
                    inv += w/(CL*CR)
                    graphs[3] += 1
                assert inv*I==1
                if l and r:
                    assert rat(z,S,l,r)==I*rat(z,S+V,l,r)/(rat(z,S+l,V,r)*rat(z,S+r,V,l))
                    graphs[4] += 1
    # Two redundant noisy copies of one uniform bit. Both arms alone
    # almost saturate the joint posterior, hence omitting one costs little.
    b = F(999,1000)
    pair = b*b+(1-b)**2
    full = 2*b*b/pair
    single = b/pair
    assert full>F(1999,1000) and single<F(1002,1000)
    assert full/single**2==2*pair
    return tuple(graphs)


def local_capsules():
    # Four successive cuts, alternating from the left and from the right.
    # Every probability and density ratio is recomputed by summation.
    rng = Random(5507)
    counts = [0]*5
    states = tuple(product(BITS,repeat=4))  # u, v, x, y
    keys = tuple(product(BITS,repeat=2))
    def matrix():
        return {k:F(rng.randrange(1,12)) for k in keys}
    def span(k,j):
        vals = [k[s]/j[s] for s in keys]
        return max(vals)/min(vals)
    for _ in range(8):
        L,A,B,R=matrix(),matrix(),matrix(),matrix()
        H = [matrix() for _ in range(6)]
        U = {}
        for i,j in product(range(6),BITS):
            U[i,j] = {(u,v,x,y):L[j,u]*A[u,x]*H[i][x,y]*B[y,v]*R[v,1]
                      for u,v,x,y in states}
        W = {k:sum(p.values()) for k,p in U.items()}
        seg = {}
        for i,h in enumerate(H):
            for j in BITS:
                p=U[i,j]
                for n in range(5):
                    for z,w in marginal(p,lambda x:x[:n]).items():
                        private=F(1)
                        if n>=1:
                            private*=L[j,z[0]]
                        if n>=2:
                            private*=R[z[1],1]
                        if n>=3:
                            private*=A[z[0],z[2]]
                        if n>=4:
                            private*=B[z[3],z[1]]
                        seg[i,j,z]=w/private
                        if n==4:
                            assert seg[i,j,z]==h[z[2],z[3]]
        for i,j in combinations(range(6),2):
            r = W[i,0]*W[j,1]/(W[j,0]*W[i,1])
            assert max(r,1/r)<=span(H[i],H[j])
            counts[0]+=1
            for k in range(6):
                assert span(H[i],H[j])<=span(H[i],H[k])*span(H[k],H[j])
                counts[1]+=1
        for i,j in ((0,1),(2,3),(5,4)):
            p = normalize({(u,v):U[i,0][u]*U[j,1][v] for u,v in product(states,repeat=2)})
            q = normalize({(u,v):U[j,0][u]*U[i,1][v] for u,v in product(states,repeat=2)})
            cross0 = W[i,0]*W[j,1]/(W[j,0]*W[i,1])
            maxima = defaultdict(F)
            for n in range(5):
                prefix = lambda z:(z[0][:n],z[1][:n])
                m,m2 = marginal(p,prefix),marginal(q,prefix)
                for (u,v),w in m.items():
                    cross = seg[i,0,u]*seg[j,1,v]/(seg[j,0,u]*seg[i,1,v])
                    assert m2[u,v]/w==cross0/cross
                    counts[2]+=1
                for z in p:
                    maxima[z] = max(maxima[z],m2[prefix(z)]/m[prefix(z)])
            for x in set(maxima.values()):
                assert x*sum(w for z,w in p.items() if maxima[z]>=x)<=1
                counts[3]+=1
        # Two independent completion labels under a true joint posterior.
        # Test the same-code cells for each actual row and against their sum.
        probs = normalize({z:W[z[0],0]*W[z[1],1] for z in product(range(6),repeat=2)})
        for m in (1,2,3,4):
            cat = lambda z:(z[0]%m,z[1]%m)
            freq = marginal(probs,cat)
            for threshold in (F(1,100),F(1,6),F(2,5)):
                mass_low = sum(w for z,w in probs.items() if freq[cat(z)]<=threshold)
                assert mass_low<=m*m*threshold
                counts[4]+=1
    return tuple(counts)


def small_ball():
    rng = Random(950)
    cases = records = 0
    for n in range(2,8):
        I = range(n)
        joint = normalize({(x,y):rng.randrange(1,17)+70*(x==y)
                           for x,y in product(I,repeat=2)})
        p = marginal(joint,lambda z:z[0])
        q = marginal(joint,lambda z:z[1])
        for r in range(3):
            close = {(x,y) for x,y in joint if abs(x-y)<=r}
            ball = {x:sum(q[y] for y in I if (x,y) in close) for x in I}
            for m in (2,3,5,9,20):
                hit = sum(p[x]*(1-(1-ball[x])**m) for x in I)
                bad = sum(p[x] for x in I if m*ball[x]>=1)
                assert hit>=bad*(1-(1-F(1,m))**m)
                cases += 1
                for a in (2,3,4,8):
                    mass0 = sum(joint[x,y] for x,y in close
                                if a*joint[x,y]<m*p[x]*q[y])
                    assert mass0<=bad+F(1,a)
                    records += 1
    return cases,records


def physical():
    v = [1/math.tanh(math.pi*s/32) for s in (1,3)]
    upper = 4*math.prod(v)/sum(v)**2
    assert 0 < upper**3 < upper < 1
    iso, elongated = [],[]
    for n in (8,32,128,512,2048):
        iso.append(2*n*math.asinh(math.sin(math.pi/n)))
        elongated.append(2*n*math.asinh(math.sin(math.pi/(n*n))))
        if n>=32:
            assert 4*math.sin(math.pi/n)**2 < 1/math.log(n)
    assert iso==sorted(iso) and abs(iso[-1]-2*math.pi)<1e-5
    assert elongated==sorted(elongated,reverse=True) and elongated[-1]<.004
    assert F(4,3)**3==F(64,27) and 4*math.pi<32 and 2-40*F(1,20)==0
    assert math.isclose(4*(1-math.cos(math.pi)),8)
    count = 0
    for p,q,a,b in product(range(1,6),repeat=4):
        K = lambda j:p*a**j+q*b**j
        assert K(1)*K(3)-K(2)**2==p*q*a*b*(a-b)**2
        count += 1
    for beta in (0.4,1.,3.):
        assert 0<math.tanh(beta)**500<math.tanh(beta)**50<1
    return f'U1 {upper:.6g}, {upper**3:.6g}; Maxwell {iso[-1]:.7g}, {elongated[-1]:.7g}; heat {count}'


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--lean',action='store_true')
    args = parser.parse_args()
    print('ESP manuscript labels, relative links',manuscript())
    print('ESP7–12 mirror slots and squares',slots_and_gram())
    print('ESP14–17 common events, clips, heads and characters',common_event(),characters())
    print('ESP19–24,33 thresholds, tails, restrictions, trials, dependent rows',groups())
    print('ESP26–29 Bayes rows, valid and broken separations',bayes(),separation())
    print('ESP35–40 count tests',count_bands())
    print('ESP43–46 prefix sequences, moments, one-step tests',disclosure())
    print('ESP47–53 outer switches, omissions, inner switches, swaps, fake rows',holes())
    print('ESP57–58 true paths, maximal tails, row tests, inverse martingales',chain())
    print('ESP59–64 caps, completions, single arms, cross ratios, redundancy',arms())
    print('ESP65–69 contractions, triangles, scans, maximal tails, codes',local_capsules())
    print('ESP70–71 small balls and extra records',small_ball())
    print(physical())
    if args.lean:
        lean()
    print('ESP OK')

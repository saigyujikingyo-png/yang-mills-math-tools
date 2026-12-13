"""Offline regression for the round-98 swap lemmas. Standard library only."""
from __future__ import annotations

import itertools
import json
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

from slab import verify_slab
from thin import verify_thin
from actual import verify_actual


def trace_cylinder(n, h, bits):
    """Half-edge graph on one (time, space) cylinder, all endpoints included."""
    bottom = lambda i: 1
    def edge(t, i):
        if t == 0:
            return bottom(i)
        if t == h:
            return 0
        return (bits >> (n*(t-1)+i)) & 1
    def vert(t, i):
        return (bits >> (n*(h-1+t)+i)) & 1
    G = defaultdict(list)
    D = {}
    corners = {}
    words = {}
    for t in range(h):
        for i in range(n):
            j = (i+1) % n
            f = ("face", t, i)
            v = ((t,i), (t,j), (t+1,j), (t+1,i))
            colors = (edge(t,i), vert(t,j), edge(t+1,i), vert(t,i))
            words[f] = (v, colors)
            corners[f] = set()
            for k, z in enumerate(v):
                if colors[k] != colors[k-1]:
                    corners[f].add(z)
                    G[f].append(z)
                    G[z].append(f)
                    D[f,z] = (-1,1,1,-1)[k]
                    D[z,f] = -D[f,z]
    assert G and all(len(x) % 2 == 0 for x in G.values())
    witnesses = []
    for start in sorted(key for key in G if len(key) == 2):
        while G[start]:
            w = start
            tour = [w]
            wind = 0
            while G[w]:
                z = G[w].pop()
                G[z].remove(w)
                wind += D[w,z]
                w = z
                tour.append(w)
            assert w == start and wind % (2*n) == 0
            if (wind//(2*n)) % 2:
                witnesses.append(tour)
    assert witnesses
    q = witnesses[0]
    visits = q[1::2]
    length = len(visits)
    assert length >= n and 2*len(set(visits)) >= length
    chosen = {}
    for z, f, w in zip(q[::2], visits, q[2::2]):
        if z[1] != w[1]:
            chosen[f[2]] = f
    assert len(chosen) == n
    pivots = []
    for i in range(n-1):
        f = chosen[i]
        pivot = min(z for z in corners[f] if z[1] == i)
        assert all(pivot not in corners[chosen[k]] for k in range(i+1, n-1))
        pivots.append(pivot)
    return length, [(words[chosen[i]],pivots[i]) for i in range(n-1)]


# Q8 codes are ±1, ±2, ±3, ±4 for ±1, ±i, ±j, ±k.
MUL = ((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
Q8 = (1,2,3,4,-1,-2,-3,-4)


def mul(a,b):
    return MUL[abs(a)-1][abs(b)-1] * (1 if a*b>0 else -1)


def inv(a):
    return a if abs(a) == 1 else -a


def prod(*x):
    a = 1
    for b in x:
        a = mul(a,b)
    return a


def check_raw():
    counts = {}
    candidate = None
    for n,h in ((4,2),(3,3),(6,1)):
        lengths = Counter()
        for i in range(2**((2*h-1)*n)):
            k, selected = trace_cylinder(n,h,i)
            lengths[k] += 1
            if n == 4 and (candidate is None or k >= candidate[0]):
                candidate = (k,selected)
        counts[f"{n}x{h}"] = {"total":sum(lengths.values()),"k_min":min(lengths),"k_max":max(lengths)}
    rng = random.Random(9987)
    _, selected = candidate
    piv = [p for _,p in selected]
    matrices = [[rng.choice(Q8) for _ in range(4)] for _ in selected]
    # The words are evaluated at arbitrary fixed input fields. Only the
    # relative gauges at the chosen pivots are integrated.
    images = set()
    for values in itertools.product(Q8,repeat=len(piv)):
        g = defaultdict(lambda:1,zip(piv,values))
        out = []
        for ((v,col),_),u in zip(selected,matrices):
            out.append(prod(*(prod(g[v[j]], u[j], inv(g[v[(j+1)%4]])) if col[j] else u[j]
                              for j in range(4))))
        images.add(tuple(out))
    assert len(images) == 8**len(piv)
    return {"cylinders":counts,"Haar_pivot_images_Q8":len(images)}


def face(a):
    # e^{beta(1+Re q)}, beta = log 2
    return 4 if a == 1 else 1 if a == -1 else 2


def ring_weight(x,g):
    w = 1
    for t, a in enumerate(x):
        b = x[(t+1)%len(x)]
        for i,j in itertools.combinations(range(3),2):
            w *= face(prod(a[i], a[j], inv(a[i]), inv(a[j])))
        for s,u in zip(a,b):
            w *= face(prod(g[t],u,inv(g[t]),inv(s)))
    return w


def root_weight(E,W,bit):
    x,y,z,u,v,l = E
    if bit:
        x,z = z,x
    return ring_weight((x,y),W[:2])*ring_weight((z,u,v),(W[2],l,W[3]))


def permanent(A):
    # subset recurrence, indexed by remaining columns
    n = len(A)
    tab = {0:1}
    for mask in range(1,1<<n):
        i = n-mask.bit_count()
        tab[mask] = sum(A[i][j]*tab[mask^(1<<j)] for j in range(n) if mask & (1<<j))
    return tab[(1<<n)-1]


def pool_table():
    """Three ordinary pairs of Q8 circles of lengths 2 and 3, one spatial vertex."""
    rng = random.Random(981230)
    n = 3
    states = [(bits,pi) for bits in itertools.product(range(2),repeat=n)
              for pi in itertools.permutations(range(n))]
    for trial in range(100):
        pick = lambda: rng.choice(Q8)
        C = []
        W = []
        for j in range(n):
            x,y,z,u,v = [tuple(pick() for _ in range(3)) for _ in range(5)]
            C.append((min(x,z),y,max(x,z),u,v,pick()))
            W.append(tuple(pick() for _ in range(4)))
        a = [[[root_weight(C[i],W[j],k) for k in (0,1)] for j in range(n)] for i in range(n)]
        weight = {s:math.prod(a[i][s[1][i]][s[0][i]] for i in range(n)) for s in states}
        Z = [sum(weight[s] for s in states if s[0][0] == k) for k in (0,1)]
        if min(Z)*8 > sum(Z) and Z[0] != Z[1]:
            break
    else:
        raise AssertionError("unbalanced fixture")
    for k in (0,1):
        matrix = [[a[i][j][k] if not i else sum(a[i][j]) for j in range(n)] for i in range(n)]
        assert permanent(matrix) == Z[k]
    def proposal(s):
        b,pi = s
        free = list(range(n))
        q = Q(1)
        for i in range(n):
            choice = {}
            for j in free:
                m = [[sum(a[l][p]) for p in free if p != j] for l in range(i+1,n)]
                # Deliberately bias each positive subpermanent differently.
                for k in ((b[0],) if i == 0 else (0,1)):
                    choice[j,k] = a[i][j][k]*permanent(m)*(20+(i+2*j+3*k)%5)
            q *= Q(choice[pi[i],b[i]],sum(choice.values()))
            free.remove(pi[i])
        return q
    q = {s:proposal(s) for s in states}
    aff = []
    for k in (0,1):
        seq = [s for s in states if s[0][0] == k]
        assert sum(q[s] for s in seq) == 1
        aff.append(sum(math.sqrt(Q(weight[s], Z[k])*q[s]) for s in seq))
    corr = minmass = Q(0)
    score = path = 0.
    for s in states:
        for y in states:
            if s[0][0] == y[0][0]:
                continue
            p = Q(weight[s],sum(Z))*q[y]
            r = Q(weight[y],sum(Z))*q[s]
            ratio = r/p
            corr += p
            assert p*min(1,ratio) == r*min(1,1/ratio)
            minmass += min(p,r)
            score += float(p) * (2*math.sqrt(ratio)/(1+float(ratio)))
            path += math.sqrt(p*r)
    assert corr == 1
    ideal = 2*math.sqrt(Q(math.prod(Z),sum(Z)**2))
    assert abs(score-path) < 1e-12 and abs(score-ideal*math.prod(aff)) < 1e-12
    assert score < ideal and float(minmass) >= 1-math.sqrt(1-score**2)
    return {"fixture":trial,"permanent":list(map(str,Z)), "states":len(states),
            "path_pairs":len(states)**2//2,"posterior_score":round(ideal,11),
            "proposal_score":round(score,11),"MH_acceptance":round(float(minmass),11)}


def h2(p):
    p = float(p)
    return -sum(v*math.log(v) for v in (p,1-p) if v > 0)


def bern_binary_pool():
    # Full support, one unoriented orbit, unequal prior and unequal channels.
    a,b,c,d = Q(57,100),Q(3,100),Q(8,100),Q(32,100)
    p = a+b
    q = a+c
    lam = (a*d-b*c)**2/(p*(1-p)*q*(1-q))
    ideal = 2*math.sqrt(p*(1-p))
    vals = {}
    def binom(n,k,r):
        return Q(0) if k < 0 or k > n else math.comb(n,k)*r**k*(1-r)**(n-k)
    for n in (1,2,3,4,8,16,32,64,128,256):
        A = delta = 0.
        for i in range(n+1):
            x = a*binom(n-1,i-1,q)+b*binom(n-1,i,q)
            y = c*binom(n-1,i-1,q)+d*binom(n-1,i,q)
            assert x+y == binom(n,i,q)
            A += 2*math.sqrt(x*y)
            delta += float(x+y)*(h2(p)-h2(x/(x+y)))
        assert 0 <= delta <= float(lam)*sum(1/k for k in range(1,n+1))/n
        assert 0 <= ideal-A <= 2*math.sqrt(delta)
        vals[str(n)] = [round(A,10),round(delta,10)]
    assert all(x[0]<y[0] for x,y in itertools.pairwise(vals.values()))
    # For this 2x2 table Tr[(k*k)^j] = 1+lambda^j.
    # Recheck the cycle identity including a strict density cutoff.
    def matmul(A,B):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
    ntrials = 0
    for R in (Q(6,5), Q(2), Q(10)):
        mu = (p,1-p)
        nu = (q,1-q)
        weights = ((a,b),(c,d))
        f = [[weights[i][j]/(mu[i]*nu[j]) for j in range(2)] for i in range(2)]
        k = [[s if s <= R else Q(0) for s in row] for row in f]
        A = [[sum(mu[i]*k[i][j]*k[i][l]*nu[l] for i in range(2)) for l in range(2)]
             for j in range(2)]
        tr = [None]
        D = [[1,0],[0,1]]
        for n in range(1,7):
            D = matmul(A,D)
            tr.append(D[0][0]+D[1][1])
            L = Q(0)
            for i in range(n+1):
                for j in range(n+1):
                    m = [[k[int(r>=i)][int(c0>=j)] for c0 in range(n)] for r in range(n)]
                    x = permanent(m)/math.factorial(n)
                    L += binom(n,i,p)*binom(n,j,q)*x*x
            F = Q(0)
            for pi in itertools.permutations(range(n)):
                seen = set()
                factor = Q(1)
                for j in range(n):
                    if j in seen:
                        continue
                    cnt = 0
                    while j not in seen:
                        seen.add(j)
                        j = pi[j]
                        cnt += 1
                    factor *= tr[cnt]
                F += factor
            assert L == F/math.factorial(n)
            assert L <= math.prod(1+(R-1)/j for j in range(1,n+1))
            ntrials += 1
    return {"ideal":round(ideal,10),"A_M_Delta_M":vals,"cycle_identities":ntrials}


def main():
    data = {"actual_SU2":verify_actual(), "raw":check_raw(), "pool_Q8":pool_table(), "anonymous_binary":bern_binary_pool(),
            "slab_SU2":verify_slab(), "thin":verify_thin(Q8,prod,inv,face)}
    result = json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False)
    file = Path(__file__).with_name("results.json")
    print(result)
    assert json.loads(file.read_text(encoding="utf-8")) == data
    print("verified results.json")


if __name__ == "__main__":
    main()

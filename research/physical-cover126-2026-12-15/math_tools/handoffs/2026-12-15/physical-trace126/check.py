#!/usr/bin/env python3
"""Finite checks for TX1–99. No network, generated files, or simulation data."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, exp, factorial, log
from pathlib import Path
import random
import re


def check_text():
    source = Path(__file__).with_name("README.md")
    doc = source.read_text(encoding="utf-8")
    tags = list(map(int, re.findall(r"\\tag\{TX(\d+)\}", doc)))
    assert tags == list(range(1, 100)), tags
    for opening, closing in [(r"\[", r"\]"), (r"\(", r"\)"),
                             (r"\begin{aligned}", r"\end{aligned}"),
                             (r"\begin{split}", r"\end{split}")]:
        assert doc.count(opening) == doc.count(closing), (opening, closing)
    links = set(re.findall(r"\]\((\.\.?/[^)#]+)", doc))
    for target in links:
        assert (source.parent / target).is_file(), target
    print(f"text: {len(tags)} tags, {len(links)} distinct relative links")


def check_lifts_and_words():
    lifts = 0
    for S, j in product((16, 32, 64, 128, 256), range(-7, 2)):
        T = 12*S
        g = F(2)**j
        for r in (2, 3, 4, g, 3*g/2, 2*g):
            k = F(2*T)/r
            assert k.denominator == 1
            p = (-F(r)/2, F(r)/2)
            assert (T+k*p[0], T+k*p[1]) == (0, 2*T)
            lifts += 1
        for j0 in range(1, 8):
            r = 2*j0*T
            assert (-r//2+j0*T, r//2+j0*T) == (0, 2*j0*T)
            lifts += 1
        for x in (0, 16*g, S//4):
            for mirror in (False, True):
                coords = []
                for k in (1, 2, 3):
                    t = k*S if not mirror else -S//2-k*S
                    u = (x-t) % S
                    v = (u+2*t) % (2*T)
                    assert u == (x + mirror*(S//2)) % S
                    coords.append(v)
                assert all((v-coords[0]) % (2*T) ==
                           ((1-2*mirror)*2*S*k) % (2*T)
                           for k, v in enumerate(coords))
                lifts += 1
    words = 0
    cuts = Counter()
    for n in range(2, 10):
        # A one bit denotes Q immediately after this slot.
        size = 2*n
        mask = (1 << size)-1
        for word in range(1 << size):
            if word | (((word << 1) & mask) | (word >> (size-1))) != mask:
                continue
            origin = (word & -word).bit_length()-1
            q = [(word >> ((origin+s) % size)) & 1 for s in range(size)]
            starts = [0]
            while size-starts[-1] > n:
                stop = starts[-1]+n
                starts.append(stop if q[stop] else stop-1)
            assert 2 <= len(starts) <= 3
            for i, j in zip(starts, starts[1:]+[size]):
                assert q[i] and q[j % size]
                assert len({a % n for a in range(i, j)}) == j-i
            words += 1
            cuts[len(starts)] += 1
    print(f"geometry: {lifts} lifts and basis changes, {words} surviving words, cuts {dict(cuts)}")


def check_recursion():
    cases = 0
    worst = [0, 0]
    for n in range(2, 71):
        # Moving k anchors/nonanchors. The last factor is always a singleton.
        costs = Counter()
        for k in range(1, n+1):
            costs[n-k] += comb(n, k)
            costs[k] += comb(n-1, k) if k <= n-1 else 0
            costs[k-1] += comb(n-1, k-1)
        assert costs[n] == 0
        for i in range(1, n):
            assert costs[i] <= 3*comb(n, i)
            cases += 1
        if n <= 12:
            by_masks = Counter()
            for mask in range(1, 2**n):
                by_masks[n - mask.bit_count()] += 1
                by_masks[(mask >> 1).bit_count()] += 1
            assert costs == by_masks
        worst.append(1+sum(3*comb(n, i)*worst[i] for i in range(1, n)))
        assert worst[n] <= factorial(n)*8**n
    # Distribution-level WV13 for an exchangeable hypergeometric population.
    def fall(n, m):
        return factorial(n)//factorial(n-m) if 0 <= m <= n else 0
    def prob(k, r):
        return F(fall(7, r)*fall(6, k-r), fall(13, k))
    for n in range(2, 8):
        for z in product(range(2), repeat=n):
            terms = []
            constant = F()
            for mask in range(2**n):
                S = [[], [], []]
                for i, b in enumerate(z):
                    S[(1+(i == 0)) if (mask >> i) & 1 else 0].append(b)
                term = F((-1)**mask.bit_count())
                for part in S:
                    term *= prob(len(part), sum(part))
                terms.append(term)
                constant += (-1)**mask.bit_count()*F(7, 13)**sum(z)*F(6, 13)**(n-sum(z))
            assert constant == 0 and terms[0] == prob(n, sum(z))
            cases += 1
    print(f"TX10: {cases} exact subset and recurrence checks")


def rel(x, y):
    return float(x)*log(float(x/y)) if x else 0.0


def tv(p, q):
    return sum(abs(p.get(k, 0)-q.get(k, 0)) for k in set(p) | set(q))/2


def check_mixtures():
    """Two genuinely different Bernoulli mixtures with identical n-column law."""
    count = 0
    for n in range(2, 10):
        m = n+1
        p = {u: F(comb(m, u), 2**n) for u in range(0, m+1, 2)}
        q = {v: F(comb(m, v), 2**n) for v in range(1, m+1, 2)}
        law = {u: (1-F(u, m), F(u, m)) for u in range(m+1)}
        def samples(k, j):
            return law[k][1]**j * law[k][0]**(n-j)
        r = defaultdict(F)
        zvu = defaultdict(F)
        for j in range(n+1):
            a = sum(p[u]*samples(u, j) for u in p)
            b = sum(q[v]*samples(v, j) for v in q)
            assert a == b > 0
            for u, v in product(p, q):
                val = comb(n, j)*p[u]*q[v]*samples(u, j)*samples(v, j)/a
                r[u, v] += val
                for z in (0, 1):
                    zvu[z, u, v] += val*F(j if z else n-j, n)
        assert all(sum(r[u, v] for u in p) == q[v] for v in q)
        assert all(sum(r[u, v] for v in q) == p[u] for u in p)
        pi = [F(1, 2), F(1, 2)]
        P = {(z, y): sum(p[u]*law[u][z]*law[u][y] for u in p)
             for z, y in product((0, 1), repeat=2)}
        assert all(P[z, y] == sum(q[v]*law[v][z]*law[v][y] for v in q)
                   for z, y in P)
        ivu = sum(rel(x, p[u]*q[v]) for (u, v), x in r.items())
        hu = -sum(rel(x, 1) for x in p.values())
        hv = -sum(rel(x, 1) for x in q.values())
        iu = sum(rel(x, r[u, v]*law[v][z]) for (z, u, v), x in zvu.items())
        iv = sum(rel(x, r[u, v]*law[u][z]) for (z, u, v), x in zvu.items())
        assert iu*n <= hu-ivu+1e-10 and iv*n <= hv-ivu+1e-10
        for a in (F(1, 4), F(1, 2), F(1), F(3, 2), F(3)):
            sub = {(u, v): min(x, a*p[u]*q[v]) for (u, v), x in r.items()}
            alpha = sum(sub.values())
            pu = {u: sum(sub[u, v] for v in q) for u in p}
            zg = {(z, u): sum(zvu[z, u, v]*sub[u, v]/r[u, v]
                             for v in q if r[u, v]) for z, u in product((0, 1), p)}
            Q = {(z, u, v): sub[u, v]*zg[z, u]/(alpha*pu[u])
                 for z, u, v in product((0, 1), p, q)}
            assert sum(Q.values()) == 1
            D = sum(rel(x, pi[z]*r[u, v]) for (z, u, v), x in Q.items())
            assert D*float(alpha) <= float(alpha)*(2*log(float(1/alpha))+
                                                 log(float(a/alpha)))+iu+1e-10
            for bits in range(16):
                def delta(z, u, v):
                    return sum(((bits >> (2*z+y)) & 1)*(law[u][y]-law[v][y])
                               for y in range(2))
                mgf = sum(float(pi[z]*r[u, v])*exp(n*float(delta(z, u, v)**2)/4)
                          for z, u, v in Q)
                assert mgf <= 5+1e-10
                test = sum(float(x*delta(z, u, v)**2) for (z, u, v), x in Q.items())
                assert n*test/4 <= D+log(mgf)+1e-10
                count += 1
        # Unnormalized powers r_j = p(P_uv P_vu ...), all rational.
        path = {(i, j): p[i]*int(i == j) for i, j in product(p, p)}
        powers = []
        for j in range(1, 9):
            if j % 2:
                path = {(i, v): sum(path[i, u]*r[u, v]/p[u] for u in p)
                        for i, v in product(p, q)}
                end = q
            else:
                path = {(i, u): sum(path[i, v]*r[u, v]/q[v] for v in q)
                        for i, u in product(p, p)}
                end = p
            assert sum(path.values()) == 1
            powers.append(sum(a*a/(p[i]*end[j0]) for (i, j0), a in path.items()))
            if j % 2 == 0:
                assert powers[j//2-1] == sum(path[i, i]/p[i] for i in p)
            joint = {(x, y): sum(a*law[i][x]*law[j0][y]
                                 for (i, j0), a in path.items())
                     for x, y in P}
            cost = sum(a*abs(law[i][1]-law[v][1]) for (i,v),a in r.items())
            assert tv(P, joint) <= j*cost
        assert list(reversed(sorted(powers))) == powers
    print(f"TX11–17: {count} capped test tables, 64 alternating products")


def check_orbits_and_shears():
    checked = 0
    for i, j, k in product(range(9), repeat=3):
        m = i+2*j+4*k
        if not m:
            continue
        a1, a2 = F(i, m), F(2*j, m)
        target = a1+min(a2, (1-a1)/2)+max(F(0), 1-a1-2*a2)/4
        best = F()
        for n1, n2, n4 in product(range(i+1), range(j+1), range(k+1)):
            used = n1+4*n2+16*n4
            if used > m:
                continue
            for size, remaining in ((1, i-n1), (2, j-n2), (4, k-n4)):
                extra = min(F(m-used, size), size*int(remaining > 0))
                best = max(best, F(n1+2*n2+4*n4, m)+extra/m)
        assert best == target, (i,j,k,best,target)
        checked += 1
    shears = 0
    for mod, K in product((5, 6, 7), (3, 4, 7, 10)):
        # Independent uniform triples. Count collisions modulo the simultaneous sign
        # by accumulating canonical pair classes instead of sampling each pair.
        laws = [Counter() for _ in range(K)]
        for x,y,z in product(range(mod), repeat=3):
            for j in range(K):
                v = ((y+j*x) % mod, z)
                w = ((-y-j*x) % mod, (-z) % mod)
                laws[j][min(v,w)] += 1
        b = [sum(F(c, mod**3)**2 for c in law.values()) for law in laws]
        assert len(set(b)) == 1
        assert sum(b)/K <= F(2,K)+K*K*F(2,mod**3)
        shears += 1
    print(f"TX23, TX25: {checked} orbit budgets, {shears} shear panels")


def rank_binary(rows):
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length()-1
            if j in pivots:
                row ^= pivots[j]
            else:
                pivots[j] = row
                break
    return len(pivots)


def check_flow():
    theta = F(7, 9)
    def weight(div):
        return 1+theta if div == 0 else 1-theta
    closed = [(2*t+x, 2*(1-t)+x) for t,x in product((0,1), repeat=2)]
    closed += [(2*t+x, 2*t+(1-x)) for t,x in product((0,1), repeat=2)]
    joint = defaultdict(F)
    for bits in product(range(2), repeat=len(closed)):
        div = [0]*4
        for (a,b),x in zip(closed, bits):
            div[a] ^= x
            div[b] ^= x
        w = F(1, 2**len(closed))
        for x in div:
            w *= weight(x)
        joint[bits[0]^bits[1], bits[2]^bits[3]] += w
    assert sum(joint.values()) == 1+theta**4
    for (a,b),w in joint.items():
        assert w == (1+theta**2*(-1)**(a ^ b))**2/4
    # Ordinary and diagonal connected open two-layer slabs.
    bands = [
        ([(0,1),(1,0),(2,3),(3,2),(0,2),(1,3)], (0,1), (2,3)),
        ([(0,2),(0,3),(1,2),(1,3)], (0,0,1,1), (2,2,3,3)),
    ]
    checks = 0
    for edges, start, finish in bands:
        for walls in product(range(2), repeat=len(start)+len(finish)):
            base = [0]*4
            for i,x in zip(start+finish, walls):
                base[i] ^= x
            K = F()
            for bits in product(range(2), repeat=len(edges)):
                div = base[:]
                for (a,b),x in zip(edges, bits):
                    div[a] ^= x
                    div[b] ^= x
                w = F(1,2**len(edges))
                for x in div:
                    w *= weight(x)
                K += w
            assert K == 1+theta**4*(-1)**sum(walls)
            checks += 1
    shape = (8,8,2,2)
    V = list(product(*(range(k) for k in shape)))
    inc = {v: 0 for v in V}
    edges = []
    flows = [0]*4
    dp = dm = 0
    for v,d in product(V, range(4)):
        w = list(v)
        w[d] = (w[d]+1) % shape[d]
        w = tuple(w)
        bit = 1 << len(edges)
        edges.append((v,w))
        inc[v] ^= bit
        inc[w] ^= bit
        if v[d] == shape[d]-1:
            flows[d] ^= bit
        if d in (0,1):
            if (v[0]+v[1]) % 8 == 7:
                dp ^= bit
            if (v[0]-v[1]) % 8 == (7 if d == 0 else 0):
                dm ^= bit
    matrix = list(inc.values())
    r = rank_binary(matrix)
    assert r == len(V)-1
    assert rank_binary(matrix+flows) == r+4
    assert rank_binary(matrix+[dp ^ flows[0] ^ flows[1], dm ^ flows[0] ^ flows[1]]) == r
    def report(center):
        def inside(v):
            return v[0] in (7,0,1) and (v[1]-center) % 8 in (7,0,1)
        return [1 << i for i,(a,b) in enumerate(edges) if inside(a) and inside(b)]
    a,b = report(0),report(4)
    ra = rank_binary(matrix+a)-r
    rb = rank_binary(matrix+b)-r
    assert rank_binary(matrix+a+b)-r == ra+rb
    assert rank_binary(matrix+a+b+flows)-r == ra+rb+4
    print(f"TX26: 256 closed flows, {checks} open kernels, {len(edges)} edges, "
          f"report dimensions {ra}+{rb}, four independent fluxes")


def determinant_mod(rows, p):
    rows = [list(row) for row in rows]
    val = 1
    for i in range(len(rows)):
        k = next((j for j in range(i, len(rows)) if rows[j][i] % p), None)
        if k is None:
            return 0
        if i != k:
            rows[i], rows[k] = rows[k], rows[i]
            val = -val
        pv = rows[i][i] % p
        val = val*pv % p
        inv = pow(pv, -1, p)
        for j in range(i+1,len(rows)):
            factor = rows[j][i]*inv % p
            if factor:
                for k in range(i, len(rows)):
                    rows[j][k] = (rows[j][k] - factor*rows[i][k]) % p
    return val % p


def check_group():
    rng = random.Random(126)
    mons = sorted((m for m in product(range(6), repeat=3) if sum(m) <= 5),
                  key=lambda v: (sum(v),v))
    ix = {m:i for i,m in enumerate(mons)}
    assert len(mons) == 56
    assert sum(m[0] for m in mons) == 70
    generators = [ix[g] for g in ((1,0,0),(0,1,0),(0,0,1))]
    prod = [[ix.get(tuple(x+y for x,y in zip(a,b))) for b in mons] for a in mons]
    trials = 0
    for p in (7,11,13):
        s = next(i for i in range(2,p) if pow(i,(p-1)//2,p) == p-1)
        def multiply(left, right):
            z = defaultdict(int)
            for i,a in left.items():
                for j,b in right.items():
                    k = prod[i][j]
                    if k is not None:
                        z[k] += a*b
            return {k:v%p for k,v in z.items() if v % p}
        def scale(i):
            return s if mons[i] == (0,0,5) else 1
        for a,g in enumerate(generators):
            failures = [j for j,k in enumerate(prod[g]) if k is not None and scale(j) != scale(k)]
            assert bool(failures) == (a == 2)
        for case in range(6):
            while True:
                polys = [{i:rng.randrange(p) for i in range(1,56)} for _ in range(3)]
                Q = [[f[g] for g in generators] for f in polys]
                det = determinant_mod(Q,p)
                if det:
                    break
            cols = []
            for m in mons:
                val = {0:1}
                for n,f in zip(m,polys):
                    for _ in range(n):
                        val = multiply(val,f)
                cols.append(val)
            # Determinants are unchanged by taking a transpose.
            T = [[f.get(i,0) for i in range(56)] for f in cols]
            assert determinant_mod(T,p) == pow(det,70,p)
            for a,g in enumerate(generators):
                for i,j in enumerate(prod[g]):
                    assert multiply(polys[a],cols[i]) == ({} if j is None else cols[j])
            trials += 1
    p = 7
    pairs = triples = 0
    for a,b in product(product(range(p), repeat=3), repeat=2):
        if any((a[i]*b[j]-a[j]*b[i])%p for i,j in ((0,1),(0,2),(1,2))):
            pairs += 1
        if (a[1]*b[2]-a[2]*b[1])%p:
            triples += 1
    assert pairs == (p**3-1)*(p**3-p)
    assert triples == (p**3-p)*(p**3-p**2)  # fixing the first vector e_1
    print(f"TX27–29: {trials} substitutions on 56 monomials, "
          f"{pairs} independent pairs, {triples} completions of e_1 over F_7")



def check_spectral_projection():
    """Walsh eigenvectors diagonalize both the two-copy Gram and the label chain."""
    from math import asin, pi, sqrt

    def multiply(xs):
        result = F(1)
        for x in xs:
            result *= x
        return result

    def law(flips, coords):
        return multiply(p if bit else 1-p for bit,p in zip(coords,flips))

    checks = 0
    hashes = 0
    walks = 0
    # Rational choices of e and 2 sqrt(e (1-e)).
    for n, (err, affinity) in product(range(1, 7),
                    ((F(0), F(0)),(F(1,26),F(5,13)),(F(1,10),F(3,5)),
                     (F(1,5),F(4,5)), (F(1,2),F(1)))):
        assert affinity**2 == 4*err*(1-err)
        states = list(product((0,1),repeat=n))
        dist = 2*err*(1-err)
        Q = {x:law([dist]*n,x) for x in states}
        independent = F(1,2**n)
        overlap = sum(min(y, independent) for y in Q.values())
        gram = {x:law([(1-affinity)/2]*n,x) for x in states}
        assert sum(gram.values()) == 1
        assert sum(x*x for x in gram.values()) <= overlap
        for k in (1,2,3,6,12):
            chi = sum((1+2/pi*asin(float(affinity**sum(x))))**k
                      for x in states)/2**n-1
            assert chi <= k*sqrt(float(overlap))+2**k*float(overlap)+1e-9
            hashes += 1
        for prob in (F(0),F(1,37),F(1,4),F(1,2)):
            flips = [prob*(1-F(i,2*n)) for i in range(n)]
            sigma = {x:multiply(1-2*t for bit,t in zip(x,flips) if bit)
                     for x in states}
            omega = 1-multiply(1-t+t*affinity for t in flips)
            assert sum(gram[x]*(1-sigma[x]) for x in states) == omega
            gap = 1-max(s for x,s in sigma.items() if any(x))
            assert (1-overlap)*gap <= 2*omega
            for theta in (F(1,100),F(1,10),F(1,3),F(2,3)):
                rank = sum(s >= 1-theta for s in sigma.values())
                lost = sum(gram[x] for x,s in sigma.items() if s < 1-theta)
                assert lost*theta <= omega
                for limit in range(n+1):
                    accepted = [x for x in states if sum(x) <= limit]
                    hit = sum(Q[x] for x in accepted)
                    beta = independent*len(accepted)
                    # Rational check of hit <= sqrt(hit*lost)+sqrt(beta*rank).
                    excess = hit*hit-hit*lost-beta*rank
                    assert excess <= 0 or excess**2 <= 4*hit*lost*beta*rank
                    checks += 1
            for j in range(1, 7):
                parity = [(1-(1-2*t)**j)/2 for t in flips]
                both = [dist+(1-2*dist)*r for r in parity]
                Qj = {x:law(both,x) for x in states}
                energy = sum((1-sigma[x]**j)*gram[x] for x in states)
                assert tv(Q,Qj) <= 2*energy <= 2*j*omega
                walks += 1
    print(f"TX30–38: {checks} projection tests, {walks} walks, {hashes} hash checks")



def check_four_wall():
    words = 0
    for n in range(1,9):
        bad = 0
        for w in product(range(4),repeat=n):
            distinct = set(w)
            missed = not ({0,1} <= distinct or {2,3} <= distinct)
            if missed:
                bad += 1
                assert len(distinct) <= 2
        assert bad == 4*2**n-4
        words += 4**n

    tests = 0
    # Four noisy walls sampled independently given a common uniform bit string.
    # The first two bits transform under the two transverse centers.
    # Each nonempty Walsh set J has one symmetric + three orthogonal wall modes.
    for k, flip in product(range(2,10), (F(1,100),F(1,10),F(1,3))):
        size = 2**k
        rate = (1-2*flip)**2
        ome = 1-((1+rate)/2)**k
        beta = F(1,size)
        lambdas = [(F(1),1)]
        for j in range(1,k-1):
            lambdas.append(((1+3*rate**j)/4,comb(k-2,j)))
        gap = 1-lambdas[1][0] if len(lambdas)>1 else F(1)
        # h_0(W) = 2^{(k-2)/2} 1_{suffix(W)=suffix(z)}
        # The mean square of its non-constant projection is 1-2^{-(k-2)}.
        D = sum(F(3,4)*comb(k-2,j)*(1-rate**(2*j)) for j in range(k-1))/2**(k-2)
        assert D <= 3*ome
        assert (1-F(1,2**(k-2)))*gap <= D
        assert 1 <= 4*beta + 8*D/gap
        assert 1-beta <= F(3,4)+2*D/gap
        for theta in (F(1,100),F(1,10),F(1,4),F(2,5)):
            rank = sum(mult for val,mult in lambdas if val >= 1-theta)
            loss = D/theta
            excess = F(1,4)-loss-beta*rank
            assert excess <= 0 or excess**2 <= 4*loss*beta*rank
            tests += 1
        for j in range(1,9):
            q = ((1+rate**j)/2)**k
            assert 1-q <= 2*j*ome
            tests += 1
    print(f"TX39–46: {words} ordered sweeps, {tests} neutral spectra and chain checks")


def check_diagonal_grid():
    periods = rows = lifts = 0
    for S in (48, 96, 144, 192):
        for g in (F(1, 8), F(1, 4), F(1, 2), F(1), F(2)):
            for r in (2, 3, 4, g/16, 3*g/32, g/8):
                k = F(2*S)/r
                assert k.denominator == 1
                assert (-S+k*F(r)/2, S+k*F(r)/2) == (0, 2*S)
                periods += 1
            assert (-S * 12 + 12*S, S * 12 + 12*S) == (0, 24*S)
            m = int(S/(64*g))
            for sign in (-1, 1):
                levels = defaultdict(list)
                for i, j in product(range(m), repeat=2):
                    t, x = 16*g*i, sign*16*g*j
                    u, v = t+x, x-t
                    assert (v-u, v+u) == (-2*t, 2*x)
                    levels[u].append(v)
                points = sorted(levels)
                assert not points or points[-1]-points[0] <= S/2
                assert all(b-a >= 16*g for a, b in zip(points, points[1:]))
                for u0 in points:
                    vs = sorted(levels[u0])
                    assert vs[-1]-vs[0] <= S/2
                    assert all(b-a >= 32*g for a, b in zip(vs, vs[1:]))
                    slots = []
                    for v in vs:
                        for mirror in (0, 1):
                            normal, tangent = [], []
                            for k in (1, 2, 3):
                                u = 2*k*S if not mirror else -S-2*k*S
                                t, x = (u-v)/2, (v+u)/2
                                tr, xr = -F(S)/2-x, -F(S)/2-t
                                assert (tr+xr, xr-tr) == (-S-u, v)
                                a = (-2*t) % (2*S)
                                # The lift of a through the seam also shifts c'.
                                c = (a + 2*u) % (48*S)
                                normal.append(a)
                                tangent.append(c/2)
                                lifts += 1
                            assert len(set(normal)) == 1
                            assert normal[0] == (v+mirror*S) % (2*S)
                            assert all((tangent[k]-tangent[0]) % (24*S) ==
                                       ((1-2*mirror)*2*S*k) % (24*S)
                                       for k in (1, 2))
                            slots.append((normal[0], v))
                    if len(vs) >= 2:
                        slots.sort()
                        order = [v for _, v in slots]
                        assert order[:len(vs)] == order[len(vs):]
                        cycle = [a for a, _ in slots]
                        assert min(y-x for x, y in zip(cycle, cycle[1:]+[cycle[0]+2*S])) >= 5*g
                    rows += 1
    print(f"TX47–50: {periods} pure periods, {rows} diagonal rows, {lifts} reflected lifts")


def check_all_positions():
    seen = {((1, 0), (0, 1))}
    while True:
        more = set()
        for a, b in seen:
            more.add((b, a))
            more.add((tuple(-x for x in a), b))
        if more <= seen:
            break
        seen.update(more)
    assert len(seen) == 8
    bounds = 0
    for n, d, direction in product((48, 64, 96, 128), ((1, 0),(0, 1),(1, 1),(1, -1)),
                                   ((1, 0), (0, 1), (0, 0))):
        delta = d[0]*direction[0] + d[1]*direction[1]
        diag = d[0]*d[1] != 0
        for base in (0, n//3, n-1):
            count = 0
            for shift in range(n):
                levels = [shift, (shift + n//16) % n]
                if diag:
                    count += any((h-u+2) % n <= 4
                                 for h in (base, base+delta) for u in levels)
                else:
                    count += delta == 0 and base in levels
            assert count <= 20
            bounds += 1

    # Finite analogue of TX52–57. W=(u,r), u is a uniform k-bit word.
    # Translations move r and two center actions flip the two low bits.
    # A shifted wall outputs u with the high bit flipped at one phase.
    # On invariant suffix characters the averaged heatbath has eigenvalue
    # (1-2/n)^2 on those containing the high bit, 1 otherwise.
    tests = collisions = 0
    for k in range(3, 8):
        size, beta = 2**k, F(1, 2**k)
        high = size//2
        for u, v in product(range(size), repeat=2):
            amp = sum((u ^ c) == (v ^ b) for c, b in product(range(4), repeat=2))/4
            assert amp == int(u//4 == v//4)
            collisions += int(amp**2)
        for n in (8, 16, 32):
            coverage = Counter()
            for a in range(0, size, 4):
                def sign(u):
                    return 1-2*((u & a).bit_count() % 2)
                expected = (1-2*F(1, n))**2 if a & high else F(1)
                for w in (0, high, size-1):
                    value = 0
                    for shift in range(n):
                        label = w ^ (high if not shift else 0)
                        value += sum(sign(label ^ (high if shift == r else 0)) for r in range(n))
                        for c in range(4):
                            assert label ^ c == ((w ^ c) ^ (high if not shift else 0))
                    assert F(value,n*n) == sign(w)*expected
                coverage[expected] += 1
            assert sum(coverage.values()) == size//4
            D = sum((1-v)*m for v, m in coverage.items()) * F(4, size)
            for theta in (F(1, 100), F(1, 10), F(1, 5), F(2, 5)):
                rank = sum(m for v, m in coverage.items() if v >= 1-theta)
                a, b = D/theta, beta*rank
                excess = F(1,4)-a-b
                assert excess <= 0 or excess**2 <= 4*a*b
                tests += 1
    assert collisions == sum(4*2**k for k in range(3, 8))
    print(f"TX51–57: D4 order {len(seen)}, {bounds} support counts, "
          f"{tests} invariant windows, {collisions} matched center orbits")


def quaternion_product(a, b):
    # Twice the coordinates of the 24 binary tetrahedral units.
    t,x,y,z = a
    u,r,s,v = b
    out = (t*u-x*r-y*s-z*v, t*r+x*u+y*v-z*s,
           t*s+y*u+z*r-x*v, t*v+z*u+x*s-y*r)
    assert all(x % 2 == 0 for x in out)
    return tuple(x//2 for x in out)


def check_nielsen():
    units = list(product((-1, 1), repeat=4))
    units += [tuple(sign*2*int(i == j) for i in range(4))
              for j in range(4) for sign in (-1, 1)]
    unit = (2,0,0,0)
    mul = {(a,b): quaternion_product(a,b) for a,b in product(units, repeat=2)}
    inv = {u: (u[0],-u[1],-u[2],-u[3]) for u in units}
    assert set(mul.values()) == set(units)
    for u in units:
        v = unit
        for _ in range(6):
            v = mul[v,u]
            if v == unit:
                break
        assert v == unit
    transforms = 0
    for x,y,z in product(units, repeat=3):
        for which, w in enumerate((unit, y, z, mul[y,z])):
            a = mul[x,w]
            norm = 4-a[0]**2
            if norm:
                assert max(g[0]**2*norm + sum(i*j for i,j in zip(a[1:],g[1:]))**2
                           for g in (y,z,mul[y,z])) >= norm
            for move in (0,1):
                yy, zz = (mul[a,y], z) if not move else (y, mul[a,z])
                w1 = (unit, yy, zz, mul[yy,zz])[which]
                xx = mul[a,inv[w1]]
                a1 = mul[xx,w1]
                y0,z0 = (mul[inv[a1],yy],zz) if not move else (yy,mul[inv[a1],zz])
                w0 = (unit,y0,z0,mul[y0,z0])[which]
                assert (mul[a1,inv[w0]],y0,z0) == (x,y,z)
                transforms += 1
    paths = 0
    for k in range(2,9):
        for path in product((0,1), repeat=2*k+1):
            bad = [j for j in range(k+1) if path[j] and sum(path[j:j+k+1]) <= 2]
            assert len(bad) <= 2
            paths += 1
    print(f"TX58–60: {transforms} noncommuting Nielsen changes, {paths} recurrence windows")


def check_report_cap():
    panels = 0
    for n in range(2,18):
        for d in (0,1,3,7):
            # A PSD nonnegative matrix B, scaled after computing B^2.
            B = [[F(1,2*n)+F((n+i*d) * int(i == j),n) for j in range(n)]
                 for i in range(n)]
            norm = sum(b*b for row in B for b in row)
            trace = sum(B[i][i] for i in range(n))
            p = [sum(b*b for b in row)/norm for row in B]
            q = [B[i][i]/trace for i in range(n)]
            prob = F()
            for i,j in product(range(n), repeat=2):
                s = B[i][j]**2/norm
                assert s <= trace**2/norm*q[i]*q[j]
                t = s*min(p[i],q[i])/q[i]*min(p[j],q[j])/q[j]
                assert t <= s and t <= trace**2/norm*p[i]*p[j]
                prob += t
            assert 1-prob <= sum(abs(a-b) for a,b in zip(p,q))
            panels += 1
    sums = 0
    for family in ((-3,0,5),(-9,-7,0,1,2,6,9), (1,2,4,8,16)):
        powers = {0}
        for j in range(1,31):
            powers = {a+b for a in powers for b in family}
            assert len(powers) >= 1+j*(len(family)-1)
            sums += 1
    print(f"TX61–62: {panels} exact density caps, {sums} integer sumsets")


def counter_convolution(a, b):
    result = Counter()
    for i,s in a.items():
        for j,t in b.items():
            result[i+j] += s*t
    return result


def check_moment_counts():
    antichain = moments = 0
    for h in range(2,10):
        plain, gaps = Counter({0:1}), Counter({0:1})
        for level in range(1,13):
            plain = counter_convolution(plain,Counter(range(h)))
            gaps = counter_convolution(gaps,Counter(i*i+level*i for i in range(h)))
            center = plain[level*(h-1)//2]
            assert center == max(plain.values()) and max(gaps.values()) <= center
            assert level * h*h * center**2 <= 9*h**(2*level)
            antichain += 1
    for h in (1,2,5,8,16,24):
        for pattern in range(4):
            single = {}
            for j in range(1,h+1):
                mass = (1, j, 1+(j % 3), 1+int(j == 1)*h)[pattern]
                single[j] = single[-j] = mass
            w = sum(single.values())
            square = sum(a*a for a in single.values())
            power = Counter({0:1})
            for k in range(1,17):
                power = counter_convolution(power,single)
                total = sum(c*c for c in power.values())
                assert k*total**2 <= 16*square**2*w**(4*k-4)
                moments += 1
    print(f"TX70: {antichain} integer antichains, {moments} exact weighted cosine moments")


def check_spin_tensors():
    from math import pi, sin, sqrt
    cases = pairs = 0
    for r, shape, grid in ((1,[(n,) for n in range(1,21)],52),
                           (1,[(n,) for n in (2,5,7,10,13)],39),
                           (2,list(product(range(1,8),range(1,5))),16),
                           (2,[(1,1),(1,2),(4,2),(2,3),(4,3),(5,2)],15)):
        m = len(shape)
        points = list(product(range(grid), repeat=r))
        density = []
        projections = []
        for point in points:
            row = []
            for j in shape:
                val = 1.0
                for a, n in zip(point,j):
                    val *= sqrt(2)*sin(pi*(a+0.5)*n/grid)
                row.append(val)
            projections.append(row)
            density.append(sum(x*x for x in row))
        size = len(points)
        assert abs(sum(density)/size - m) < 1.e-9
        groups = Counter(k[0] for k in shape)
        diag_weight = max(groups.values()) * (2**(r-1))
        test_k = (1,2,3,4,7,10,16)
        norm = {k:0 for k in test_k}
        for i,j in product(range(size), repeat=2):
            a = sqrt(density[i]*density[j])
            p = sum(x*y for x,y in zip(projections[i], projections[j]))
            if a < 1.e-20:
                assert abs(p) < 1.e-15
                continue
            corr = p/a
            assert abs(corr) < 1+1.e-10
            for k in test_k:
                val = a*corr**k
                assert val >= k*p-(k-1)*a-1.e-8
                norm[k] += val*val
            pairs += 1
        assert abs(norm[1]/(size*size)-m) < 1.e-9
        for k in test_k:
            nrm = norm[k]/(size*size)
            assert 0 <= nrm <= m+1.e-9
            assert nrm <= 3*(m/sqrt(k)+k*k*diag_weight)
            cases += 1
    # Non-diagonal heat matrices with a two-dimensional rotation.
    mix = 0
    for a,b in product((F(0),F(1,3),F(1,2),F(1),F(5,4)), repeat=2):
        for j in range(1,20):
            u = F(j,20)
            diag = [u*a+(1-u)*b,u*b+(1-u)*a]
            B = a*a+b*b-sum(x*x for x in diag)
            assert B == 2*u*(1-u)*(a-b)**2
            assert sum(x*(1-x)**2 for x in diag) <= a*(1-a)**2+b*(1-b)**2+2*B
            mix += 1
    print(f"TX63–69, TX71: {pairs} sine row pairs, {cases} tensor panels, {mix} exact mixing costs")


def check_inside_patch():
    from math import pi
    def ent(prob):
        return -sum(x*log(x) for x in prob if x > 0)
    recurrences = panels = 0
    for label_count in range(2,10):
        rows = [(2*i+1)/(2*label_count) for i in range(label_count)]
        h, b, tv = [], [], []
        for j in range(25):
            info = mutual = loss = 0.
            for i in range(j+1):
                wt = [x**i*(1-x)**(j-i) for x in rows]
                scale = comb(j,i)*sum(wt)/label_count
                p = [t/sum(wt) for t in wt]
                a = sum(t*q for t,q in zip(rows,p))
                second = sum(t*t*q for t,q in zip(rows,p))
                pair = (second, a-second, a-second, 1-2*a+second)
                joint_ind = (a*a,a*(1-a),a*(1-a),(1-a)**2)
                info += scale*(ent((a,1-a))-sum(q*ent((t,1-t)) for t,q in zip(rows,p)))
                mutual += scale*(2*ent((a,1-a))-ent(pair))
                loss += scale*sum(abs(x-y) for x,y in zip(pair,joint_ind))/2
            h.append(info)
            b.append(mutual)
            tv.append(loss)
        assert sum(h) <= log(label_count)+1.e-10
        for i in range(len(h)-1):
            assert abs(h[i]-h[i+1]-b[i]) <= 1.e-10
            assert 2*tv[i]**2 <= b[i]+1.e-10
            recurrences += 1
        for n in range(4,24):
            assert sum(b[n//2:n]) <= 2*log(label_count)/n+1.e-10
            assert min(tv[n//2:n]) <= 2*log(label_count)**0.5/n+1.e-10
    for k in range(1,33):
        s = 2*log(k+1)
        for gap in (0.05,0.25,0.5,1,2,3):
            corr = sum(8/(pi*j)**2 * exp(-s*(gap*j)**2) for j in range(1,501,2))
            assert corr <= exp(-s*gap*gap)+1.e-12
            assert (1-corr)/2 <= 2*s**0.5*gap+1.e-9
            if gap >= 1:
                assert (1+corr)**k <= exp(k/(k+1)**2)+1.e-12
            panels += 1
    print(f"TX72–78: {recurrences} posterior entropy differences, {panels} phase code panels")


def check_conditional_spin():
    from math import pi, sin, cos, sqrt
    cases = masks = 0
    for n, zsize in product((9,13,19), (2,3,4)):
        # Finite sine quadrature. Q is conditional expectation given a
        # deterministic color of (z,angle). Use either mixed z colors or
        # z-separated bins. This does not replace the continuum in TX83.
        theta = [pi*i/(n+1) for i in range(1,n+1)]
        wt = [2*sin(x)**2/(n+1) for x in theta]
        c = [[sin(k*t)/sin(t) for t in theta] for k in range(1,n+1)]
        for a,b in product(range(n), repeat=2):
            assert abs(sum(w*x*y for w,x,y in zip(wt,c[a],c[b]))-int(a == b)) < 1.e-10
        for pattern in range(5):
            def color(z,i):
                if pattern == 0:
                    return (z,0)
                if pattern == 1:
                    return (z, int(c[z+1][i] > 0))
                if pattern == 2:
                    return (z, (2+z)*i//n)
                if pattern == 3:
                    return ((i+z) % 3, int(i >= n//2))
                return (0, (z+i) % 5)
            labels = sorted({color(z,i) for z,i in product(range(zsize),range(n))})
            q = [[sum(wt[i] for i in range(n) if color(z,i) == j) for j in labels]
                 for z in range(zsize)]
            p = [sum(row[j] for row in q)/zsize for j in range(len(labels))]
            rank = len(labels)
            def entry(k,z,h):
                return (sum(wt[i]*c[k][i] for i in range(n) if color(z,i) == labels[h])
                        /sqrt(zsize*p[h]))
            mat = [[[entry(k,z,h) for h in range(rank)] for z in range(zsize)]
                   for k in range(n)]
            def dot(x,y):
                return sum(a*b for a,b in zip(x,y))
            blocks, off = [], 0.
            for k in range(n):
                blocks.append([[dot(x,y) for x in mat[k]] for y in mat[k]])
                for t in range(n):
                    if t != k:
                        off += sum(dot(x,y)**2 for x in mat[k] for y in mat[t])
            tr = [sum(A[i][i] for i in range(zsize)) for A in blocks]
            hs = [sum(x*x for row in A for x in row) for A in blocks]
            H = rank-tr[0]
            assert abs(rank-sum(tr)) < 1.e-9
            assert abs(off-sum(x-y for x,y in zip(tr,hs))) < 1.e-9
            assert off <= 2*H+1.e-9
            e = 1-sum(max(row) for row in q)/zsize
            impurity = 1-sum(dot(row,row) for row in q)/zsize
            assert e-1.e-9 <= impurity <= 2*e+1.e-9
            assert abs(H/rank-impurity) <= sum(abs(a-1/rank) for a in p)+1.e-9
            if pattern <= 2:
                picks = []
                for z in range(zsize):
                    keep = [i for i in range(1,n) if blocks[i][z][z] >= 0.5]
                    picks.append(keep[0] if keep else None)
                for p0 in range(2,n,2):
                    loss = 0.
                    for z,j in enumerate(picks):
                        if j is None:
                            continue
                        amp = sum(w*x*abs(y) for w,x,y in zip(wt,c[p0],c[j]))
                        loss += (1-2/pi)*amp**2*(1-blocks[p0][z][z])**2
                    assert loss <= 6*off+1.e-8
                    masks += 1
            cases += 1
    # Half-wave integration checks the exact continuum coefficient,
    # including all odd-multiple cancellations, independently of quadrature.
    formulas = 0
    def primitive_cos(k,t):
        return t if not k else sin(k*t)/k
    for n in range(2,80):
        for p in range(3,100,2):
            def primitive(t):
                return (primitive_cos(p-n,t)-primitive_cos(p+n,t))/2
            integ = 2/pi*sum((-1)**i*(primitive((i+1)*pi/n)-primitive(i*pi/n))
                             for i in range(n))
            x = pi*p/(2*n)
            closed = 1/n if p == n else 4*n/(pi*(n*n-p*p))*cos(x)/sin(x)
            assert abs(integ-closed) < 1.e-11
            bad = p > n and p % n == 0 and (p//n) % 2 == 1
            if bad:
                assert abs(integ) < 1.e-11
            else:
                assert p*p*abs(integ) >= 0.1
            formulas += 1
    print(f"TX79–89: {cases} conditional projections, {masks} disjoint masks, "
          f"{formulas} analytic half-wave integrals")


def check_odd_and_sequential():
    from math import pi, sin, sqrt
    odd = sequential = 0
    for n in (6, 11, 19):
        xs = [pi*i/(n+1) for i in range(1,n+1)]
        wt = [2*sin(x)**2/(n+1) for x in xs]
        for spin in ((2,), (2,3), tuple(range(2,n+1)), tuple(range(3,n+1,2))):
            V = [[sin(k*x)/sin(x) for k in spin] for x in xs]
            d = [sqrt(sum(t*t for t in v)) for v in V]
            for k in (1,3,5,7,15,31):
                mass = 0.
                for i,j in product(range(n),repeat=2):
                    if d[i]*d[j] < 1.e-16:
                        continue
                    t = sum(a*b for a,b in zip(V[i],V[j]))/(d[i]*d[j])
                    assert t**k <= (1+t)/2+1.e-9
                    mass += wt[i]*wt[j]*d[i]*d[j]*t**k
                assert -1.e-8 <= mass <= len(spin)/2+1.e-8
                odd += 1

    for n, d in ((4,2),(5,2),(6,2),(4,3),(5,3),(3,4)):
        xs = [pi*i/(n+1) for i in range(1,n+1)]
        wt = [2*sin(x)**2/(n+1) for x in xs]
        chi = [[sin(k*x)/sin(x) for x in xs] for k in range(1,n+1)]
        for pattern in range(4):
            table = []
            for coords in product(range(n),repeat=d):
                for z in range(2):
                    w = 0.5
                    for a in coords:
                        w *= wt[a]
                    if pattern == 0:
                        label = z
                    elif pattern == 1:
                        label = z+2*(sum(coords)%2)
                    elif pattern == 2:
                        label = (sum((i+1)*a for i,a in enumerate(coords))+z)%5
                    else:
                        label = int(coords[0]*2 >= n) + 2*int(coords[-1] == z)
                    table.append((coords,z,label,w))
            rank = max(row[2] for row in table)+1
            p = [sum(w for _,_,i,w in table if i == j) for j in range(rank)]
            hs = []
            for order in (tuple(range(d)), tuple(reversed(range(d)))):
                total = [[0.]*rank for _ in range(rank)]
                H = B = 0.
                for j in range(d+1):
                    mass = defaultdict(float)
                    for a,z,i,w in table:
                        key = (tuple(a[pos] for pos in order[j+1:]),z)
                        mass[key] += w
                    for k in (range(1,n) if j < d else [0]):
                        columns = defaultdict(lambda:[0.]*rank)
                        for a,z,i,w in table:
                            key = (tuple(a[pos] for pos in order[j+1:]),z)
                            val = chi[k][a[order[j]]] if j < d else 1
                            columns[key][i] += val*w/sqrt(p[i]*mass[key])
                        tr = square = 0.
                        for i,l in product(range(rank),repeat=2):
                            entry = sum(v[i]*v[l] for v in columns.values())
                            total[i][l] += entry
                            square += entry*entry
                            if i == l:
                                tr += entry
                        if j < d:
                            H += tr
                            B += tr-square
                            assert square <= tr+1.e-9
                        else:
                            assert abs(H+tr-rank) <= 1.e-8
                assert all(abs(total[i][l]-int(i==l)) <= 1.e-8
                           for i,l in product(range(rank),repeat=2))
                assert 0 <= B+1.e-9 and B <= H+1.e-9
                hs.append(H)
                sequential += 1
            assert abs(hs[0]-hs[1]) < 1.e-8
    print(f"TX85, TX90–94: {odd} odd tensor bounds, {sequential} ordered coordinate decompositions")


def check_wave_identity():
    from math import pi, cos, sin, sqrt
    panels = 0
    # Integrate products of bounded-degree trigonometric polynomials by
    # an alias-free periodic grid. Four shifts, including odd continuation.
    for n in (2,3,5):
        size = 4*n+1
        grid = range(size)
        trig = [[sqrt(2)*sin(2*pi*k*i/size) for k in range(1,n+1)] for i in grid]
        for seed in range(4):
            A = [[(0 if seed == 0 and k != l else ((3*k+5*l+seed)%7)-3)
                  for l in range(n)] for k in range(n)]
            F0 = [[sum(A[k][l]*trig[i][k]*trig[j][l]
                       for k,l in product(range(n),repeat=2)) for j in grid] for i in grid]
            direct = sum((F0[(i+s)%size][j]+F0[(i-s)%size][j]
                          -F0[i][(j+s)%size]-F0[i][(j-s)%size])**2
                         for i,j,s in product(grid,repeat=3))/(4*size**3)
            expected = sum(A[k][l]**2 for k,l in product(range(n),repeat=2) if k != l)
            assert abs(direct-expected) < 1.e-8
            for k,l in product(range(1,n+1),repeat=2):
                v = [cos(2*pi*k*i/size) for i in grid]
                w = [cos(2*pi*l*i/size) for i in grid]
                assert abs(sum((a-b)**2 for a,b in zip(v,w))/size-int(k!=l)) < 1.e-9
                assert abs(sum((a-b)**2 for a,b in product(v,w))/size**2-1) < 1.e-9
            panels += 1
    # Rank-one orthogonal projection in a larger space, compressed to
    # one or two coordinates. The complement is charged even when every
    # retained compression has no off-diagonal matrix element.
    compressed = 0
    for a,b,c in product(range(1,7),repeat=3):
        norm = a*a+b*b+c*c
        for side in ((a,), (a,b)):
            trace = F(sum(x*x for x in side),norm)
            out = sum(F(x*x*y*y,norm*norm) for x in side
                      for y in ((b,c) if len(side)==1 else (c,)))
            assert out == trace-trace**2
            compressed += 1
    print(f"TX95–97: {panels} four-shift identities, {compressed} non-surjective compressions")


def check_strong_budget():
    tables = 0
    source = random.Random(12699)
    for labels in range(2,10):
        for dim in range(2,9):
            for mode in range(3):
                rows = []
                for i in range(labels):
                    raw = [source.randrange(1,6) + (0,4,100)[mode]*int(j == i%dim)
                           for j in range(dim)]
                    rows.append([F(v,sum(raw)) for v in raw])
                prior = [sum(row[a] for row in rows)/labels for a in range(dim)]
                e = 1-sum(max(row[a] for row in rows) for a in range(dim))/labels
                cells = []
                for a,b in product(range(dim),repeat=2):
                    same = sum(row[a]*row[b] for row in rows)/labels
                    ind = prior[a]*prior[b]
                    cells.append((same/ind,ind))
                left = F(1,labels)
                hit = F(0)
                for ratio, mass in sorted(cells,reverse=True):
                    take = min(left,mass)
                    hit += take*ratio
                    left -= take
                    if not left:
                        break
                assert 1-3*e <= hit and hit**2 <= 1-e
                assert e/2 <= 1-hit <= 3*e
                tables += 1
    print(f"TX98–99: {tables} exact optimal tests at false budget 1/labels")


if __name__ == "__main__":
    check_text()
    check_lifts_and_words()
    check_recursion()
    check_mixtures()
    check_orbits_and_shears()
    check_flow()
    check_group()
    check_spectral_projection()
    check_four_wall()
    check_diagonal_grid()
    check_all_positions()
    check_nielsen()
    check_report_cap()
    check_moment_counts()
    check_spin_tensors()
    check_inside_patch()
    check_conditional_spin()
    check_odd_and_sequential()
    check_wave_identity()
    check_strong_budget()


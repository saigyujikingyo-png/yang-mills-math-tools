"""Offline finite checks for BPT1–27. No production trajectories or network access."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

total = Counter()
errors = defaultdict(float)


def check(tag, x, y=0, tol=3e-10):
    gap = float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    assert math.isfinite(gap) and gap < tol, (tag, gap, tol)
    errors[tag] = max(errors[tag], gap)
    total[tag] += 1


def le(tag, x, y):
    check(tag, np.maximum(np.asarray(x)-np.asarray(y), 0.0))


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here.parents[3]/"VerifiedCore")).resolve()
    release = (root/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("A precompiled Mathlib is needed for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here/"Audit.lean"
    run = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, text=True)
    print(run.stdout, end="")
    run.check_returncode()
    proofs = re.findall(r"'Bandpath237\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Bandpath237\.(\w+)' does not depend on any axioms", run.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) and len(names) >= 28
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)
    print("BPT Lean", len(names))


def geometry():
    """Check all plaquette types, suppress the two periodic transverse coordinates."""
    for k, d, j in ((64, 11, 1), (80, 20, 2), (104, 31, 3)):
        a, b = k//2, 3*k//2
        h = 2*j
        cuts = (a-3*h-j, a-3*h+j, b+3*h-j, b+3*h+j)
        assert 4*h+2 < d and 0 < cuts[0] < cuts[-1] < 2*k
        L = 4*k

        def step(t, x, dim):
            return (t+(dim == 0), (x+(dim == 1)) % L)

        def shoulder(t, x, dim):
            if t != 0 or dim == 0:
                return False
            return (x < 2*k and not a <= x < b) if dim == 1 else (x <= 2*k and not a < x < b)

        def piece(t, x, dim):
            if abs(t) > d or shoulder(t, x, dim) or (x in cuts and dim != 1):
                return -1
            return sum(cx <= x for cx in cuts) % 4

        shell = set()
        for (u, v), t, x in product(combinations(range(4), 2), range(-d-2, d+2), range(L)):
            edges = [(t, x, u), (t, x, v), (*step(t, x, u), v), (*step(t, x, v), u)]
            labels = {piece(*e) for e in edges} - {-1}
            assert len(labels) <= 1
            if any(abs(e[0]) <= d and not shoulder(*e) for e in edges):
                shell.update(e for e in edges if abs(e[0]) > d)
            total["plaquettes"] += 1
        assert {t for t, x, dim in shell} == {-d-1, d+1}
        assert all((-d-1, x, 0) in shell for x in range(L))
        report = shell | {(0, x, dim) for x in range(L) for dim in range(4) if shoulder(0, x, dim)}
        assert max(Counter(e[1] for e in report).values()) <= 12


def binomial(n, p):
    return [(r, math.comb(n, r)*p**r*(1-p)**(n-r)) for r in range(n+1)]


def cutoff(L, t):
    a = [0]*(L+1)
    for r in range(min(L, math.floor(L*t))+1):
        for j in range(r, L+1):
            a[j] += math.comb(L, r)*math.comb(L-r, j-r)*(-1)**(j-r)
    assert sum(map(abs, a)) <= 3**L
    return np.asarray(a, dtype=float)


def signed_paths(seed):
    """Exact transition matrices for one tiny conditional two-copy system."""
    triples = np.array(list(product(range(2), repeat=3)), dtype=int)
    w = np.array([1+(17*l+9*r+3*z+7*l*r+(seed+2)*(l+3*r+2*z+3*l*z)) % 31
                  for l, r, z in triples], dtype=float)
    w /= w.sum()
    state = np.array([np.r_[u, v] for u, v in product(triples, repeat=2)])
    mu = np.kron(w, w)
    count = len(mu)
    ext = state[:, [0, 1, 3, 4]]
    stay = np.zeros((count, count))
    flip = np.zeros_like(stay)
    U = np.zeros_like(stay)
    # Proposal chooses one of two layouts, samples both hidden bits uniformly
    # and accepts in proportion to the unnormalised physical weight.
    for s, x in enumerate(ext):
        original = mu*np.all(ext == x, axis=1)
        switched = mu*np.all(ext == x[[0, 3, 2, 1]], axis=1)
        den = original.sum()+switched.sum()
        stay[s], flip[s] = original/den, switched/den
        ratio = switched.sum()/original.sum()
        U[s] = (original/original.sum()-ratio*switched/switched.sum())/(1+ratio)
    # Equal right reports still define two positions. Flip on the exchanged
    # label, even though the observed external values agree.
    equal = ext[:, 1] == ext[:, 3]
    check("position multiplicity", stay[equal], flip[equal])
    check("position multiplicity", flip[equal].sum(1), .5)
    check("projection", stay-flip, U)
    check("projection", U@U, U)
    check("projection", mu[:, None]*U, U.T*mu)
    heat = np.eye(count)
    for c in range(3):
        keep = np.delete(state, [c, c+3], axis=1)
        P = np.all(keep[:, None] == keep[None], axis=2)*mu[None]
        P /= P.sum(1)[:, None]
        check("projection", P@P, P)
        heat += P
    A = (stay+heat)/5
    B = flip/5
    K = A-B
    check("projection", (A+B).sum(1), 1)
    check("projection", mu@(A+B), mu)
    root = np.sqrt(mu)
    symmetric = K*root[:, None]/root[None]
    lam, basis = np.linalg.eigh(symmetric)
    assert min(lam) > -1e-13 and max(lam) < 1-1e-9
    mass = (root@basis)**2
    check("projection", mass.sum(), 1)
    plus, minus = mu.copy(), 0*mu
    for step in range(1, 65):
        plus, minus = plus@A+minus@B, minus@A+plus@B
        c = 1-2*minus.sum()
        check("moment", c, mass@(lam**step))
        le("moment", .8**step, c)
        for cut in [.25, .625, .95, .99]:
            nu = mass[lam > cut].sum()
            b = cut**step
            le("window", b*nu, c)
            le("window", c, nu+b*(1-nu))
            u, y = math.sqrt(1-nu), math.sqrt(1-c)
            le("window", y, u+math.sqrt(1-b))
            le("window", u, y+math.sqrt(b))
    # All possible four sampled prefix signs, retaining their common history.
    d, L = 4, 4
    lift = np.block([[A, B], [B, A]])
    gaps = np.linalg.matrix_power(lift, d)
    dist = {(): np.r_[mu, 0*mu]}
    for j in range(L):
        next_dist = {}
        for prefix, row in dist.items():
            after = row@gaps
            next_dist[prefix+(1,)] = np.r_[after[:count], 0*mu]
            next_dist[prefix+(-1,)] = np.r_[0*mu, after[count:]]
        dist = next_dist
    check("cutoff", sum(p.sum() for p in dist.values()), 1)
    for b, bp in ((.1, .49), (.52, .79), (.45, .99)):
        coeff = cutoff(L, (b+bp)/2)
        samples = [(coeff@np.array((1,)+s), row.sum()) for s, row in dist.items()]
        X = lam**d
        actual = np.polynomial.polynomial.polyval(X, coeff)@mass
        check("cutoff", sum(x*p for x, p in samples), actual)
        leakage = math.exp(-L*(bp-b)**2/2)
        low, high = mass[X <= b].sum(), mass[X <= bp].sum()
        le("cutoff", low-leakage, actual)
        le("cutoff", actual, high+leakage)
        # Empirical average over two independent path words before clipping.
        avg = sum(math.sqrt(min(1, max(0, (x+y)/2)))*p*q
                  for x, p in samples for y, q in samples)
        le("cutoff", avg, math.sqrt(actual+3**L/math.sqrt(2)))
        total["prefix pairs"] += len(samples)**2


def batch(n, p):
    return [(min(1, math.sqrt(2*r/n)), w) for r, w in binomial(n, p)]


def prefix_law(n, p, R):
    for words in product(batch(n, p), repeat=R):
        mass = math.prod(t for _, t in words)
        acc, log, geo = 1., 0., 1.
        for j, (y, _) in enumerate(words, 1):
            acc *= y
            log += acc/j
            geo += acc
        yield 1-words[0][0], log, geo, mass


def readouts():
    for j in range(41):
        p = j/80
        y = math.sqrt(2*p)
        prev = 0.
        for n in range(1, 49):
            law = batch(n, p)
            v = sum(x*w for x, w in law)
            le("root", prev, v)
            le("root", v, y)
            le("root", sum(abs(x-y)*w for x, w in law), math.sqrt(2/n))
            prev = v
    for (p, q), n, R in product([(.01, .48), (.25, .25), (.43, .08), (.5, 0.)],
                                (1, 2, 3), (1, 2, 3)):
        y = [math.sqrt(2*r) for r in (p, q)]
        v = [sum(x*w for x, w in batch(n, r)) for r in (p, q)]
        z = math.prod(1-x for x in y)
        D = -math.log(z) if z else math.inf
        sr = math.sqrt(2/n)
        trials = np.zeros(5)
        a = (1+2*p+q)/3
        conditional = 0.
        for l, r in product(prefix_law(n, p, R), prefix_law(n, q, R)):
            Z, L, G, mass = l[0]*r[0], l[1]+r[1], l[2]*r[2], l[3]*r[3]
            trials += mass*np.array([Z, L, G, min(L, 1.5), min(G, 3.)])
            conditional += mass*sum(w*max(0, k/n-Z) for k, w in binomial(n, a))
            total["batch pairs"] += 1
        check("batches", trials[0], math.prod(1-x for x in v))
        check("batches", trials[1], sum(x**j/j for x in v for j in range(1, R+1)))
        check("batches", trials[2], math.prod(sum(x**j for j in range(R+1)) for x in v))
        le("batches", abs(conditional-max(0, a-z)), .5/math.sqrt(n)+2*sr)
        e, h = max(0, a-z), min(a, z)
        le("batches", a*trials[1], -(h*math.log(h) if h else 0)+2*e*sum(1/j for j in range(1, R+1)))
        le("batches", a*trials[2], 1+e*(R+1)**2)
        le("batches", trials[3], min(1.5, D))
        le("batches", trials[4], min(3., 1/z if z else math.inf))
        le("batches", min(1.5, D)-trials[3], 2*R*sr+2*math.exp(1.5)*(1-math.exp(-1.5))**(R+1)/(R+1))
        le("batches", min(3., 1/z if z else math.inf)-trials[4],
           (R+1)**2*R*sr+6*(2/3)**(R+1))
    assert sum(1/j for j in range(1, 101))/4 > 1.29 > 1.23 > -math.log(1-1/math.sqrt(2))
    # Reusing a marked start can break the lower estimator. Conditional odd
    # probabilities are 1/2 on a rare marked type and 1/100 off it.
    a = .1
    assert a*.5 > a*math.sqrt(2*(a*.5+(1-a)*.01))
    # Common A, two perfectly correlated costs with nonconstant conditional means.
    assert F(1, 2)*(F(1, 4)**2+F(3, 4)**2) != (F(1, 2)*(F(1, 4)+F(3, 4)))**2


def toy_signed():
    # In a general positive two-state model the signed mean from one
    # particular start can be negative, even for a PSD signed operator.
    p = np.array([.25, .75])
    e = np.array([1., -1.])
    U = .5*e[:, None]*(p*e)[None]
    reset = np.tile(p, (2, 1))
    K = np.block([[(reset+U)/2, (reset-U)/2], [(reset-U)/2, (reset+U)/2]])
    assert K.min() > 0 and (U@np.ones(2))[0] == -.25
    check("two-state", K.sum(1), 1)
    check("two-state", p@(U@np.ones(2)), .125)
    check("two-state", U@U, U/2)


def exact_cutoffs():
    # Endpoints included, including atoms exactly at either moving threshold.
    for L, lo, hi in product((1, 3, 7, 18, 30), (F(1, 20), F(1, 5)), (F(3, 5), F(19, 20))):
        cut = (lo+hi)/2
        a = [int(x) for x in cutoff(L, cut)]
        for x in [F(0), lo/2, lo, cut, hi, (hi+1)/2, F(1)]:
            prob = sum(math.comb(L, r)*x**r*(1-x)**(L-r)
                       for r in range(math.floor(cut*L)+1))
            assert prob == sum(c*x**j for j, c in enumerate(a))
            eps = math.exp(-L*float(hi-lo)**2/2)
            assert int(x <= lo)-eps <= float(prob) <= int(x <= hi)+eps
            total["exact cutoff"] += 1



def corrected():
    """One-batch lower estimator and the independent pilot. Enumerate counts."""
    for C in (1.01, 1.25, 1.99, 2.5, 4., 9.5, 20.):
        def g(x):
            return 1/max(1-x, 1/C)
        threshold = (1-1/C)**2/2
        for n in (1, 2, 5, 13, 40, 125, 400):
            lam = 1/(1+4*C*C/n)
            for p in [0., 1e-8, threshold, .99*threshold, .5] + [i/120 for i in range(1, 60)]:
                y = math.sqrt(2*p)
                law = batch(n, p)
                mean = sum(x*w for x, w in law)
                mse = sum((x-y)**2*w for x, w in law)
                le("correction", mse, 2/n)
                le("correction", mse, 2*y*(y-mean))
                gy = g(y)
                est = sum((1+lam*(g(x)-1))*w for x, w in law)
                le("correction", est, gy)
                if 0 < y < 1-1/C:
                    le("correction", C-1/(2*y), 2*C*C*y*(1-y))
                total["one batch"] += 1
        for n in (1, 3, 7):
            lam = 1/(1+4*C*C/n)
            eps = 2*C*math.sqrt(2/n)+(1-lam)*math.log(C)
            for p, q in [(.01, .13), (.38, .25), (.5, 0.), (.001, .02)]:
                z = (1-math.sqrt(2*p))*(1-math.sqrt(2*q))
                cap = 1/max(1/C, z)
                dist = defaultdict(float)
                for (x, u), (y, v) in product(batch(n, p), batch(n, q)):
                    est = min(C, (1+lam*(g(x)-1))*(1+lam*(g(y)-1)))
                    dist[est] += u*v
                val = sum(t*w for t, w in dist.items())
                logval = sum(math.log(t)*w for t, w in dist.items())
                le("joint", val, cap)
                le("joint", cap-val, C*eps)
                le("joint", logval, math.log(cap))
                le("joint", math.log(cap)-logval, eps)
                for a in (.05, .55, .99):
                    trial = [(0., 1-a)]+[(t, a*w) for t, w in dist.items()]
                    J = 2
                    choose = sum(w*v for (x, w), (y, v) in product(trial, repeat=J)
                                 if (x+y)/J > 1)
                    result = 1+choose*(a*val-1)
                    e = max(0, a-z)
                    le("pilot", result, 1+C*e)
                    le("pilot", 1+e-1/C-C*eps-C/(2*math.sqrt(J)), result)
                    le("pilot", max(0, a*val-1), C*e)
                    le("pilot", e, 1/C+max(0, a*cap-1))
                    le("pilot", max(0, a*val-1)-(result-1), C/(2*math.sqrt(J)))
                    total["independent pilot"] += 1
    assert 23/4 > 2+math.sqrt(2)


def inner_envelopes(s, M, ratio):
    """DCP-style binary cyclic model with nonconstant internal reports.
    Compute every conditional first/second moment and deletion by exact fractions.
    """
    bits = list(product(range(2), repeat=s))
    slots = list(product(range(M), repeat=s))
    Z = 2/(1+ratio)
    H0 = F(2)
    K = lambda u, v: ratio if u != v else F(1)
    mu = sum(math.prod(K(x[i], x[i-1]) for i in range(s)) for x in bits)/2**s
    avg_m = avg_k = F(0)
    deleted = [F(0)]*len(bits)
    for report in bits:
        def edge(i, u, v):
            p = F(2+(5*i+3*u+2*v+u*v) % 7, 10)
            return K(u, v)*2*(p if report[i] else 1-p)
        def value(x, drop):
            return math.prod((edge(i, x[i], x[i-1]) for i in range(s)
                              if not drop[i] and not drop[i-1]), start=F(1))
        weights = {x: value(x, (0,)*s) for x in bits}
        eta = sum(weights.values())/2**s
        etaJ = {mask: sum(value(x, mask) for x in bits)/2**s for mask in bits}
        pr = eta/mu/2**s
        for j, mask in enumerate(bits):
            deleted[j] += pr*etaJ[mask]/eta
        # A column with slot zero reserved. Each candidate needs one choice per node.
        pool_count = 2**(M*s)
        mean = second = upper = F(0)
        pushed = defaultdict(F)
        capped = {}
        for pool in product(bits, repeat=M):
            path_weights = []
            u = F(0)
            for slot in slots:
                x = tuple(pool[slot[i]][i] for i in range(s))
                path_weights.append(weights[x])
                pushed[x] += weights[x]
                mask = tuple(int(t == 0) for t in slot)
                bad_edges = sum(bool(mask[i] or mask[i-1]) for i in range(s))
                u += value(x, mask)*H0**bad_edges
            w = sum(path_weights)/M**s
            u /= M**s
            assert w <= u
            if pool[1:] in capped:
                assert capped[pool[1:]] == u
            capped[pool[1:]] = u
            mean += w
            second += w*w
            upper += u
            total["inner pools"] += 1
        assert mean == eta*pool_count
        assert all(pushed[x]/(mean*M**s) == weights[x]/(eta*2**s) for x in bits)
        kappa = upper/(eta*pool_count)
        bound = sum(F((M-1)**(s-sum(mask)), M**s)*(16*Z*Z*H0**2)**sum(mask)*etaJ[mask]/eta
                    for mask in bits)
        assert kappa <= bound
        avg_k += pr*kappa
        avg_m += pr*second/(eta**2*pool_count)
        total["inner reports"] += 1
    assert all(val <= Z**(2*sum(mask)) for val, mask in zip(deleted, bits))
    assert avg_k <= (1+16*Z**4*H0**2/M)**s
    assert avg_m <= (1+Z**2*H0**2/M)**s


def orbit_costs():
    """Do the true orientation average given each common boundary before taking roots."""
    choices = list(product(range(2), repeat=2))
    for seed in range(18):
        for b in range(3):
            def at(i, j):
                return (i, j)
            poly = {(l, r): F(1+(13*l+7*r+5*l*r+seed+3*b) % 17) for l, r in choices}
            exact = {(l, r): v*(1+F((seed+2*b+4*l+5*r) % 4, 9)) for (l, r), v in poly.items()}
            q = {(l, r): F(1+((19*b+7*seed+2*l+3*r) % 31)**2) for l, r in choices}
            prob = {w: u/sum(exact.values()) for w, u in exact.items()}
            mean = sum(prob[w]*q[w] for w in choices)
            qsum = tsum = chk1 = chk2 = F(0)
            rt = 0.
            for (l, r), (x, y) in product(choices, repeat=2):
                layouts = ((at(l, r), at(x, y)), (at(l, y), at(x, r)))
                wt = prob[(l, r)]*prob[(x, y)]
                v = [poly[i]*poly[j] for i, j in layouts]
                u = [exact[i]*exact[j] for i, j in layouts]
                Q = T = F(0)
                for (i, j), va, ua in zip(layouts, v, u):
                    th, true = va/sum(v), ua/sum(u)
                    assert th <= F(16, 9)*true
                    Q += th*(q[i]+q[j])
                    T += th*q[i]*q[j]
                    chk1 += wt*true*(q[i]+q[j])
                    chk2 += wt*true*q[i]*q[j]
                qsum += wt*Q
                tsum += wt*T
                rt += float(wt)*math.sqrt(float(T))
                total["true orbit pairs"] += 1
            assert (chk1, chk2) == (2*mean, mean**2)
            assert qsum <= F(32, 9)*mean and tsum <= F(16, 9)*mean**2
            le("orbit root", rt, float(F(4, 3)*mean))
    # A rare common boundary shows why averaging the unrooted product can fail.
    for n in range(2, 25):
        assert F(n, n) == 1 and F(n*n, n) == n


def exact_outer():
    """Smallest outside coupling, all old states and fresh pools, entirely rational."""
    for seed in range(3):
        w = [[F(1+(3*l+11*i+3*l*i+seed) % 7) for i in range(2)] for l in range(4)]
        upper = [max(col) for col in w]
        states = list(product(range(2), repeat=3))
        target = [w[2*a][x]*w[2*a+1][y] for a, x, y in states]
        target = [t/sum(target) for t in target]
        invariant = [F(0)]*len(states)
        success = [F(0)]*len(states)
        for draw in product(range(2), repeat=8):
            slot, fresh = draw[:4], draw[4:]
            s = [w[l][fresh[l]] for l in range(4)]
            new = [s[2*a]*s[2*a+1]*int((x, y) == fresh[2*a:2*a+2]) for a, x, y in states]
            A = sum(new)
            U = sum((s[l]+upper[l])*(s[l+1]+upper[l+1]) for l in (0, 2))-A
            c = A/(A+U)
            for j, f in enumerate(new):
                success[j] += c*f/A/256
            for h, (old, a, b) in enumerate(states):
                slots = list(slot)
                slots[2*old:2*old+2] = [a, b]
                mass = [[w[l][i]*(int(slots[l] == i)+int(fresh[l] == i))
                         for i in range(2)] for l in range(4)]
                raw = [mass[2*d][x]*mass[2*d+1][y] for d, x, y in states]
                R = sum(raw)-A
                assert 0 < R <= U
                fresh_prob = A*(U-R)/(U*(A+R))
                old_prob = R*(A+U)/(U*(A+R))
                assert fresh_prob+old_prob == 1
                for j, (x, y) in enumerate(zip(new, raw)):
                    cond = c*x/A+(1-c)*(fresh_prob*x/A+old_prob*(y-x)/R)
                    assert cond == y/sum(raw)
                    invariant[j] += target[h]*cond/256
                total["exact old-state updates"] += 1
        assert invariant == target
        assert [x/sum(success) for x in success] != target


def outer(n, M, seed):
    """Enumerate coupled double outer slots and old replacements using state matrices.
    n is the count of fresh outer slots, M is the count of proposals per inner pool.
    """
    states = list(product(range(2), repeat=3))
    w = np.array([[2+(5*i+7*l+2*l*i+seed) % 11 for i in range(2)]
                  for l in range(4)], dtype=float)
    F0 = w.mean(1)
    V = F0[0]*F0[1]+F0[2]*F0[3]
    target = np.array([w[2*a, x]*w[2*a+1, y] for a, x, y in states])/(4*V)
    check("outer", target.sum(), 1)
    def pair(u):
        return np.column_stack([u[:, 2*a, x]*u[:, 2*a+1, y] for a, x, y in states])
    s = 4*(n+1)*M
    assert s <= 16
    denom = 2**s
    K = np.zeros((8, 8))
    rho = np.zeros(8)
    f, f2, umean = 0., 0., 0.
    for start in range(0, denom, 1024):
        draws = (np.arange(start, min(denom, start+1024))[:, None] >> np.arange(s)) & 1
        draws = draws.reshape(-1, 4, n+1, M)
        c = draws[:, :, 1:].sum((2, 3))
        S = np.stack([n*M-c, c], axis=2)*w[None]/M
        new = pair(S)
        Fresh = new.sum(1)
        free = draws[:, :, 0, 1:].sum(2)
        S0 = np.stack([M-1-free, free], axis=2)*w[None]/M
        U = S0.sum(2)+w.max(1)[None]/M
        totalmass = U+S.sum(2)
        envelope = totalmass[:, 0]*totalmass[:, 1]+totalmass[:, 2]*totalmass[:, 3]-Fresh
        f += Fresh.sum()/denom
        f2 += Fresh@Fresh/denom
        umean += envelope.sum()/denom
        success = new/(Fresh+envelope)[:, None]
        rho += success.sum(0)/denom
        for idx, (a, x, y) in enumerate(states):
            old = draws[:, :, 0, 0].copy()
            old[:, 2*a] = x
            old[:, 2*a+1] = y
            allslots = S+S0+np.stack([1-old, old], axis=2)*w[None]/M
            raw = pair(allslots)
            R = raw.sum(1)-Fresh
            assert min(R) > 0 and np.all(R < envelope+1.e-10)
            cond0 = Fresh*(envelope-R)/(envelope*(Fresh+R))
            cond1 = R*(Fresh+envelope)/(envelope*(Fresh+R))
            check("outer", cond0+cond1, 1)
            mixture = success+(envelope/(Fresh+envelope))[:, None]*(
                (cond0/Fresh)[:, None]*new+(cond1/R)[:, None]*(raw-new))
            actual = raw/(Fresh+R)[:, None]
            check("outer", mixture, actual)
            K[idx] += actual.sum(0)/denom
        total["outer pools"] += len(draws)
    check("outer", f/(n*n*V), 1)
    check("outer", target@K, target)
    check("outer", target[:, None]*K, K.T*target[None])
    Q = K-rho[None]
    assert Q.min() > -1e-13
    check("outer", rho+target@Q, target)
    check("outer", Q.sum(1), 1-rho.sum())
    assert np.max(np.abs(rho/rho.sum()-target)) > 1e-6
    recovered = np.linalg.solve(np.eye(8)-Q.T, rho)
    check("outer", recovered, target)
    moment = 1+w.var(1)/M/F0**2
    kappa = (w.max(1)+(M-1)*F0)/M/F0
    q = 1+moment+kappa
    Qc, Tc, uv, varf = 0., 0., 0., 0.
    for i, j in [(0, 1), (2, 3)]:
        th = F0[i]*F0[j]/V
        Qc += th*(q[i]+q[j])
        Tc += th*q[i]*q[j]
        uv += th*((kappa[i]+kappa[j])/n+kappa[i]*kappa[j]/n**2)
        varf += th**2*((moment[i]+moment[j]-2)/n+(moment[i]-1)*(moment[j]-1)/n**2)
    check("outer", umean/f, uv)
    check("outer", f2/f**2-1, varf)
    le("outer", 1-rho.sum(), 4*varf+2*uv)
    le("outer", max(uv, varf), Qc/n+Tc/n**2)
    # Correct both the chosen layout and the chosen pair of terminal states.
    corr = np.array([[1+(3*i+l+seed) % 4/9 for i in range(2)] for l in range(4)])
    prob = np.array([corr[2*a, x]*corr[2*a+1, y]/2 for a, x, y in states])
    assert .5 <= min(prob) and max(prob) <= 8/9+1e-12
    exact = np.array([np.prod([w[2*a, x], w[2*a+1, y], corr[2*a, x], corr[2*a+1, y]])
                      for a, x, y in states])
    check("outer", recovered*prob/(recovered@prob), exact/exact.sum())
    return target, Q, rho


def replay():
    for seed in range(4):
        tail = np.eye(8)
        out = np.zeros(8)
        for n, M in [(1, 1), (2, 1), (1, 2), (3, 1)]:
            prior, residual, success = outer(n, M, seed)
            out += success@tail
            tail = residual@tail
            check("replay", out+prior@tail, prior)
            assert np.min(out) >= 0 and np.min(tail) >= -1e-14
        assert 0 < 1-out.sum() < 1
    for cost in [.1, 1, 2, 45, 100.5, 1e4, 1e12]:
        k = max(cost, 1)
        prob, work = 1., 0.
        j0 = math.ceil(math.log2(12*k))
        for j in range(j0+28):
            if j >= j0:
                r = j-j0
                assert prob <= 2**(-r*(r-1)/2)*(1+1e-10)
            work += prob*(1+2**j)
            prob *= min(1., 6*(k/2**j+(k/2**j)**2))
        assert work < 256*k


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    geometry()
    for seed in range(12):
        signed_paths(seed)
    readouts()
    exact_cutoffs()
    toy_signed()
    corrected()
    for s, M in [(2, 2), (2, 3), (3, 2)]:
        for ratio in (F(1, 5), F(2, 3), F(4, 5)):
            inner_envelopes(s, M, ratio)
    orbit_costs()
    exact_outer()
    replay()
    print("BPT checks", dict(total))
    print("BPT maximum absolute defect", format(max(errors.values()), ".3g"))
    if "--lean" in sys.argv:
        lean()
    print("BPT OK")


"""PI292. Local checks only. Run with python3 -I -B and NumPy, no network or files."""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product, combinations
from math import exp, log, prod, sqrt

import numpy as np


def close(x, y, eps=4e-11):
    assert abs(x-y) <= eps*max(1.0, abs(x), abs(y)), (x, y)


def entropy(v):
    return -sum(x*log(x) for x in v if x > 0)


def mutual(p):
    r, c = p.sum(axis=1), p.sum(axis=0)
    return sum(p[i, j]*log(p[i, j]/(r[i]*c[j]))
               for i, j in np.ndindex(p.shape) if p[i, j] > 0)


def cycle_checks():
    # Integer edge weights. The arbitrary volume calibration cancels.
    w = np.array([[5, 3, 2], [3, 6, 1], [2, 1, 4]], dtype=object)
    t = 7
    n = len(w)
    powers = [np.linalg.matrix_power(w, u) for u in range(2*t+1)]
    mass = np.trace(powers[t])
    diag = np.diag(powers[t]).astype(float)
    rows = [(x, prod(w[x[i], x[(i+1) % t]] for i in range(t)))
            for x in product(range(n), repeat=t)]
    assert sum(wt for x, wt in rows) == mass

    # PI15 with the exact two-point marginals.
    c = log(max(np.linalg.eigvalsh(w.astype(float))))
    tail = 0.0
    for d in range(1, t):
        p = (powers[d]*powers[t-d]).astype(float)/float(mass)
        eb = powers[d].astype(float)/np.sqrt(diag[:, None]*diag[None, :])
        x, y = (p*eb).sum()*mass/np.trace(powers[d]), (p/eb).sum()*exp(-c*(t-d))
        assert x <= 1+1e-12 and y <= 1+1e-12
        tail = max(tail, x, y)
        close(mutual(p), log(mass)+(p*np.log(eb*powers[t-d].astype(float)
                                               /np.sqrt(diag[:, None]*diag[None, :]))).sum())

    # PI17. No matrix factorization is used to build the marginal tables.
    pair_rows = 0
    widths = 0
    for a in range(t-1):
        for b in range(t-1-a):
            for g in range(1, t-a-b):
                h = t-a-b-g
                widths += 1
                joint, first, second = Counter(), Counter(), Counter()
                for x, wt in rows:
                    u, v = x[:a+1], x[a+g:a+g+b+1]
                    joint[u, v] += wt
                    first[u] += wt
                    second[v] += wt
                for (u, v), weight in joint.items():
                    top = powers[g][u[-1], v[0]]*powers[h][v[-1], u[0]]
                    bottom = powers[t-a][u[-1], u[0]]*powers[t-b][v[-1], v[0]]
                    assert weight*bottom == first[u]*second[v]*top
                    pair_rows += 1

    # PI19 checks every nontrivial ordered subset on this same cycle.
    tc_rows = 0
    for k in range(2, t+1):
        for subset in combinations(range(t), k):
            totals = Counter()
            for x, wt in rows:
                totals[tuple(x[i] for i in subset)] += wt
            for y, wt in totals.items():
                edges = prod(powers[(subset[i]-subset[i-1]) % t][y[i-1], y[i]]
                             for i in range(k))
                assert wt == edges
                tc_rows += 1

    # PI7 includes colors with negative eigenvalues. Exact integer squares.
    gap = 0
    negative = 0
    base = [(i, j) for i in range(n) for j in range(i+1)]
    for mask in range(1 << len(base)):
        a = np.zeros_like(w)
        for r, (i, j) in enumerate(base):
            if mask & (1 << r):
                a[i, j] = a[j, i] = w[i, j]
        negative += int(min(np.linalg.eigvalsh(a.astype(float))) < -1e-9)
        for k in range(1, t+1):
            u, v = np.linalg.matrix_power(a, k), np.linalg.matrix_power(w-a, k)
            rem = powers[k]-u-v
            assert (rem >= 0).all()
            assert (rem*rem).sum() <= np.trace(powers[2*k]-u@u-v@v)
            gap += 1
    for x, k in product([Q(0), Q(2, 3), Q(1), Q(9, 8)], [1, 4, 9, 51]):
        assert x**k >= k*x-(k-1)
    print(f"PI7  {gap} exact gap bounds, {negative} indefinite color masks")
    print(f"PI15/17/19  {len(rows)} paths, {widths} arm layouts, "
          f"{pair_rows} pair rows, {tc_rows} subset rows, tail max {tail:.9f}")


def signed_checks():
    # Connected three-vertex Laplacian. A head product really can be negative.
    e = np.ones(3)/sqrt(3)
    f = np.array([1., 0., -1.])/sqrt(2)
    g = np.array([1., -2., 1.])/sqrt(6)
    p, q, r = np.outer(e, e), np.outer(f, f), np.outer(g, g)

    def head(t):
        return p+exp(-t)*q

    def heat(t):
        return head(t)+exp(-3*t)*r

    anchor = heat(.25)
    scale = lambda a: np.sqrt(np.sum(a*a))
    l1 = lambda a: np.sum(abs(a))
    least, over, covered = 0, 0, 0
    for d, b in product([.04, .2, .4, 1.], [.6, 1.1, 3.]):
        a1, a2 = head(d), head(b)
        u, v = heat(d)-a1, heat(b)-a2
        assert (heat(d) > 0).all()
        assert l1(u*v-anchor*anchor) <= (scale(anchor)*(scale(u-anchor)+scale(v-anchor))
                                         +scale(u-anchor)*scale(v-anchor)+1e-12)
        assert l1(u*a2) <= scale(u-anchor)*scale(a2)+np.trace(a2)+1e-12
        hs = np.trace(head(d+b))
        sig = a1*a2/hs
        M = np.trace(a1)*np.trace(a2)/hs
        assert M <= 2+1e-12
        rr = np.sqrt(np.diag(a1)*np.diag(a2))
        rr /= rr.sum()
        env = M*np.outer(rr, rr)
        assert (abs(sig) <= env+1e-12).all()
        least = min(least, sig.min())
        close(sig.sum(), 1.)
        # Check the split in PI11 including a deliberately nonzero remainder.
        raw = heat(d)*heat(b)/np.trace(heat(d+b))
        for prob in (raw, .4*raw+.6*np.diag([1., 0, 0])):
            eps = np.maximum(0., prob-env).sum()
            assert eps <= l1(prob-sig)+1e-12
            covered += int(eps > 1e-5)
            over = max(over, eps)
            cap = entropy([eps, 1-eps])+(1-eps)*log(M/(1-eps))
            if eps > 0:
                cap += eps*log(9/eps)
            assert mutual(prob) <= cap+1e-12
    assert least < -1e-3 and covered
    print(f"PI9/11/33  minimum signed entry {least:.9f}, "
          f"{covered} positive remainders, max {over:.9f}")


def simulation_checks():
    # Nonuniform prior and overlapping channels, including two exact zeros.
    prior = np.array([.05, .15, .3, .5])
    row = np.array([[.8, .2, 0], [.25, .25, .5], [0, .3, .7], [.1, .2, .7]])
    marginal = prior@row
    v = []
    for k in range(9):
        val = loss = mean_diff = 0.
        for w in product(range(row.shape[1]), repeat=k):
            cond = np.prod(row[:, list(w)], axis=1)
            pw = prior@cond
            active = cond > 0
            val += (prior[active]*cond[active])@np.log(cond[active]/pw)
            for x in range(row.shape[1]):
                jxw = prior*row[:, x]*cond
                post = jxw.sum()/pw
                for j, pr in enumerate(jxw):
                    if pr:
                        diff = log(row[j, x]/marginal[x])-log(post/marginal[x])
                        mean_diff += pr*diff
                        loss += pr*abs(diff)
        assert loss <= entropy(prior)/(k+1)+2+1e-11
        if v:
            close(v[-1][0]+v[-1][1], val)
            assert mean_diff <= v[-1][1]+1e-11
        assert -1e-10 <= mean_diff <= entropy(prior)/(k+1)+1e-10
        v.append((val, mean_diff))
    print(f"PI26/34  0–8 replicas, last entropy gain {v[-1][1]:.9f}")


def graph(sizes):
    coords = list(product(*(range(w) for w in sizes)))
    index = {x: j for j, x in enumerate(coords)}
    edges = []
    for j, x in enumerate(coords):
        for d, s in enumerate(sizes):
            y = list(x)
            y[d] = (y[d]+1) % s
            edges.append((j, index[tuple(y)]))
    return len(coords), edges


def lattice_checks():
    # A=M=2. Frequency 1 is the real alternating character.
    sizes = (2, 2, 1, 1)
    factor = 1.21
    checked = 0
    zlist = []
    for eps in (0., .001, .07):
        f = np.eye(2)*sqrt(2)+eps
        G = (f@f.T)/2

        def terms(widths):
            n, edges = graph(widths)
            for a in product(range(2), repeat=n):
                joins = prod(G[a[i], a[j]] for i, j in edges)
                if joins:
                    yield a, 0, joins*factor**a.count(0)
                    if max(a) == 0:
                        yield a, 1, joins

        # The whole torus expansion, with no choice of time.
        z = sum(weight for _, _, weight in terms(sizes))
        zlist.append(z)
        if eps == 0:
            close(z, 2+factor**prod(sizes))
        for time, nt in enumerate(sizes):
            widths = sizes[:time]+sizes[time+1:]
            m = prod(widths)
            states = list(product(range(2), repeat=2*m))
            n = len(states)
            mat = np.zeros((n, n))
            for a, ell, weight in terms(widths):
                phi = np.array([prod(f[ai, state[i]] for i, ai in enumerate(a))
                                *(-1)**(ell*sum(state[m:])) for state in states])
                mat += weight*np.outer(phi, phi)/n
            eig = np.linalg.eigvalsh(mat)
            assert min(eig) > -2e-10
            if eps > 0:
                assert mat.min() > 0
            else:
                assert np.count_nonzero(eig > 1e-7) == 3
            close(sum(eig**nt), z)
            if m == 2:
                # Independently sum the actual two horizontal edges.
                # The other two directions have self loops, each gives G_aa.
                direct = np.zeros_like(mat)
                for i, before in enumerate(states):
                    for j, after in enumerate(states):
                        for c0, c1, y0, y1 in product(range(2), repeat=4):
                            piece = 1.
                            for u in (0, 1):
                                charge = (after[m+u]-before[m+u]+(1-2*u)*(y0-y1)) % 2
                                val = 0.
                                for a in (0, 1):
                                    k = 1. if a else (2*(charge == 0)+factor-1)
                                    val += (k*f[a, before[u]]*f[a, after[u]]*
                                            f[a, c0]*f[a, c1]*G[a, a]**2)
                                piece *= val
                            direct[i, j] += piece/(16*n)
                assert np.max(abs(direct-mat)) < 1e-11
                checked += n*n
    print(f"PI40/41  {4*len(zlist)} axis traces, {checked} direct matrix entries, "
          f"Z(0)={zlist[0]:.9f}, Z(.07)={zlist[-1]:.9f}")


def active_checks():
    cases = rows = 0
    for m, n, step in product((3, 4), (6, 8), (Q(6, 5), Q(7, 5))):
        tables = [np.zeros((m, m), dtype=np.int64) for _ in range(1+n//2)]
        z = 0
        unit = m*step.denominator
        diff = step.numerator-step.denominator
        for path in product(range(m), repeat=n):
            rows += 1
            if all(a == path[0] for a in path):
                continue
            w = prod(diff+unit*(a == path[j-1]) for j, a in enumerate(path))
            z += w
            for r in range(1, 1+n//2):
                tables[r][path[0], path[r]] += w
        diag = lambda j: 1+(step**j-1)/m
        head = m-1+step**n-m*diag(1)**n
        assert Q(z, unit**n) == head
        for r in range(1, 1+n//2):
            prob = tables[r]
            zeta = m*(diag(r)*diag(n-r)-diag(1)**n)/head
            assert Q(int(np.trace(prob)), z) == zeta
            assert len(set(np.diag(prob))) == 1
            assert len(set(prob[~np.eye(m, dtype=bool)])) == 1
            a = float(zeta)
            close(mutual(prob.astype(float)/z), a*log(m*a)+(1-a)*log(m*(1-a)/(m-1)))
            cases += 1
    print(f"PI44  {rows} active paths, {cases} exact conditional tables")


def scale_checks():
    # The following are scalar formula checks at bT=log N. No continuum claim.
    print("Nominal log N, log M/L, I_1/L, I_T/L, I_P(m log 2)/L, "
          "I_P(T/2)/L, shifted mixture error, (F(T)-2X)/log N")
    for level in (32, 80, 200, 480, 900):
        with localcontext() as ctx:
            ctx.prec = int(level/log(10))+70
            N = D(int(D(level).exp()))
            l = N.ln()
            M = D(int(N/l**3))
            n = 2**(int(log(level, 2))+5)
            m = D(max(1, int(log(level)/6)))
            b = 1/m
            T = l/b
            c = b+((N-1+b.exp())/(N-1+(2*b).exp())).ln()
            X = (N-1+b.exp())**2/(N-1+(2*b).exp())
            L = X.ln()
            F = lambda t: ((c-b)*t).exp()*(N-1+(b*t).exp())
            pi = lambda t: (M-1+(b*t).exp())/(N-1+(b*t).exp())

            def score(s):
                return -s*s.ln()-(1-s)*(1-s).ln()+(1-s)*(N-M).ln()

            def active(t):
                diag = lambda u: 1+((u*b).exp()-1)/M
                const = diag(T/n)**n
                zeta = M*(diag(t)*diag(T-t)-const)/(M-1+N-M*const)
                assert 0 < zeta < 1
                z = (-b*t).exp()
                assert abs(zeta-z) <= 5*(1/N.sqrt()+1/M+l/N)
                return zeta*(M*zeta).ln()+(1-zeta)*((1-zeta)*M/(M-1)).ln()

            i1, iT = score(pi(D(1))), score(pi(T))
            ih, ifar = active(D(2).ln()/b), active(T/2)
            shifterr = max(abs(X/F(T+z/c)-1/(1+z.exp()))
                           for z in (D(-4), D(4), -l.sqrt(), l.sqrt()))
            # (b-c)T <= (e^2-e) log(N)/N and 0 <= N-X <= (e-1)^2
            e = D(1).exp()
            assert abs(F(T)-2*X) <= 2*(e*e-e)*l+1+2*(e-1)**2
            assert abs(i1-L) <= 2/l**2
            assert abs(iT-L/2-D(2).ln()) <= 2/l**2
            assert abs(ih-M.ln()/2+D(2).ln()) <= 5*l/(N.sqrt())
            assert ifar < 5*l/(N.sqrt())
            assert shifterr < 5*l/N
            print(f"{level:4d}  {float(M.ln()/L):.8f}  {float(i1/L):.8f}  "
                  f"{float(iT/L):.8f}  {float(ih/L):.8f}  "
                  f"{float(ifar/L):.3e}  {shifterr:.3e}  {float((F(T)-2*X)/l):.8f}")


def entropy_checks():
    # Independent coordinates given one label. Each count is computed
    # from the joint table, including the r/(r-1) coefficient in PI47.
    cases = 0
    for r, common in product(range(2, 6), (1, 3)):
        data = []
        for s, w, bits in product(range(common), range(1 << r), product((0, 1), repeat=r)):
            data.append(((s, w), (s, bits), *((s, b) for b in bits)))

        def h(*ids):
            counts = Counter(tuple(d[i] for i in ids) for d in data)
            return entropy(c/len(data) for c in counts.values())

        cols = list(range(2, 2+r))
        delta = h(1, 2)-h(2)
        tc = sum(h(c) for c in cols)-h(*cols)
        close(h(0), h(1))
        close(h(0, 1)-h(0), delta*r/(r-1))
        close(h(0, 2)-h(2), delta*r/(r-1))
        close(tc, (r-1)*h(0)-r*delta)
        close(tc, (r-1)*(h(0)+h(2)-h(0, 2)))
        cases += 1
    print(f"PI46/47  {cases} entropy tables for the r/(r−1) factor")


def gate_checks():
    from math import comb
    # On the nonempty branch, enumerate the word and all four masks.
    observed = 0
    for n, q in product((1, 2, 3), (.23, .5, .8)):
        X = 1 << n
        all_g = list(product((0, 1), repeat=n))
        u = list(product((0, 1, 2), repeat=n))
        index = {x: i for i, x in enumerate(u)}
        single = np.zeros((X, len(u)))
        for i, g in enumerate(all_g):
            for mask in all_g:
                key = tuple(2 if cut else v for cut, v in zip(mask, g))
                single[i, index[key]] += q**sum(mask)*(1-q)**(n-sum(mask))
        both = np.array([np.outer(r, r).ravel() for r in single])
        legal = (both.sum(axis=0) > 0)
        pairs = list(zip(*np.nonzero(legal.reshape((len(u), len(u))))))
        both = both[:, legal]
        na = len(pairs)
        assert na == 7**n
        observed += X*(2**(4*n))
        p = both.mean(axis=0)
        joint = both.T@both/X
        corr = joint/np.sqrt(p[:, None]*p[None, :])
        assert np.allclose(joint.sum(axis=1), p)
        gram = np.block([[np.eye(na), corr], [corr.T, np.eye(na)]])/2
        val = np.linalg.eigvalsh(gram)
        lam = [(1-q*q)**k for k in range(n+1) for _ in range(comb(n, k))]
        target = [(1+v)/2 for v in lam]+[(1-v)/2 for v in lam]+[.5]*(2*(na-X))
        assert np.allclose(val, sorted(target), atol=2e-12)
        close(mutual(single.T@single/X), (1-q)**2*log(X))

        # Trace of the code indicator tests against the two projection update.
        pred = single.argmax(axis=0)
        code = np.eye(X)[[pred[i] for i, j in pairs]]
        given_b = (joint.T@code)/p[:, None]
        corr_sum = .5*np.dot(p, (code**2).sum(axis=1))
        corr_sum += .5*np.dot(p, (given_b**2).sum(axis=1))
        assert corr_sum >= .5-1e-12

        # PI56 prior list test under the conditional product reference.
        posterior = single.T/single.sum(axis=0)[:, None]
        m = single@posterior
        for b in (.17, .4, .73):
            high = (posterior >= exp(-b)).astype(int)
            for i, row in enumerate(m):
                outside = row < exp(-3*b)
                bad = high[:, outside]@high[:, outside].T > 0
                assert (single[i]@bad@single[i]) <= exp(-b)+1e-12
    print(f"PI54/56/57  9 two-projection spectra, {observed} word/mask outcomes")
    print("PI57  n, max k with eigenvalue above 3/4, log2(count)/n")
    for n in (16, 64, 256, 1024, 4096):
        k = max(i for i in range(n+1) if (1-1/sqrt(n))**i > .5)
        num = 1+sum(comb(n, i) for i in range(k+1))
        print(f"{n:4d}  {k:2d}  {log(num, 2)/n:.9f}")


def controls():
    from math import pi, tanh
    v1, v3 = (1/tanh(pi*t/32) for t in (1, 3))
    r = 2*sqrt(v1*v3)/(v1+v3)
    assert 0 < r**6 < r**2 < 1
    # These two expressions differ when one transverse edge is held fixed.
    for x in (32., 64., 128.):
        close(x*(2*pi/x), 2*pi)
    gap = lambda x: 2*pi*8/x
    close(gap(128)/gap(32), .25)
    k = lambda t: 1+exp(-t)
    assert k(1)*k(3) > k(2)**2
    print(f"Controls  U(1) ratios {r**2:.9f}, {r**6:.9f}, "
          f"Maxwell ratio {gap(128)/gap(32):.2f}, "
          f"positive two-level log curvature {log(k(1)*k(3)/k(2)**2):.9f}")



def array_checks():
    # The equal-width sectors of PI63 with fixed true positive time steps.
    cases = 0
    for a, m, k in product((2, 3, 5), (2, 4, 7), (2, 5, 12)):
        n = a*m
        f = n-1+n
        grid = 16
        intact = (1+(n**(1/grid)-1)/m)**grid
        weights = np.array([intact]*m+[1.]*(n-m)+[n-1-m*(intact-1)])/f
        close(weights.sum(), 1.)
        colors = np.eye(a)[[i//m for i in range(n)]+[0]]
        marg = weights@colors
        close(marg[0], (m-1+n)/f)
        root = np.sqrt(weights)[:, None]*colors/np.sqrt(marg)[None, :]
        update = root@root.T
        assert np.allclose(update@update, update)
        assert np.linalg.matrix_rank(update) == a
        assert np.allclose(update@np.sqrt(weights), np.sqrt(weights))
        tc = -(k-1)*np.log(marg)
        close(marg@tc, (k-1)*entropy(marg))
        cases += 1
    print(f"PI59/61/63  {cases} equal-sector tables and rank projections")
    print("PI63  log2 N, log A/L, B_unit/L, TC_peak/(kL), rank exponent")
    for n in (20, 40, 80, 160):
        for f in (.25, .5, .75):
            k = n
            A = 2**int(n*f)
            M = 2**n//A
            L = n*log(2.)
            def hc(t):
                p = (M-1+t)/(2**n-1+t)
                return entropy((p, 1-p))+(1-p)*log(A-1)
            unit = hc(exp(1.))
            peak = hc(2**n)
            close(log(A)/L, f)
            assert abs(unit/L-f) < 3/L and abs(peak/L-f/2) < 3/L
            print(f"{n:3d} {f:5.2f}  {unit/L:.8f}  {(k-1)*peak/(k*L):.8f}  "
                  f"{log(A)/L:.2f}")


if __name__ == "__main__":
    cycle_checks()
    signed_checks()
    simulation_checks()
    lattice_checks()
    active_checks()
    scale_checks()
    entropy_checks()
    gate_checks()
    array_checks()
    controls()
    print("All finite checks passed. No Wilson production inputs tested.")

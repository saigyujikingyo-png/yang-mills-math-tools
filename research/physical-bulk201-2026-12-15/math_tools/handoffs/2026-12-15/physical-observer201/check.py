"""DOB. Offline identities, finite distributions, heat filters and controls."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
            'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'
import mpmath as mp
import numpy as np
from scipy.optimize import minimize
from scipy.special import roots_hermitenorm, betainc

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026122101)


def docs():
    source = (HERE / 'README.md').read_text()
    tags = re.findall(r'\\tag\{DOB(\w+)\}', source)
    assert tags == list(map(str, range(1, 176))), tags
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', source, re.M)
    for left, right in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert source.count(left) == source.count(right)
        for block in re.findall(re.escape(left)+'(.*?)'+re.escape(right), source, re.S):
            assert block.count('{') == block.count('}'), block
            assert block.count(r'\begin{') == block.count(r'\end{'), block
    refs = re.findall(r'\]\(([^ #)]+)\)', source)
    for ref in refs:
        assert not ref.startswith('/') and (HERE/ref).is_file(), ref
    assert source.count('~~~') % 2 == 0
    print(f'Document    {len(tags)} DOB displays, {len(refs)} local links')


def lean():
    root = HERE.parents[3] / 'VerifiedCore'
    version = (root / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((root / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    source = (HERE/'Audit.lean').read_text()
    assert not re.search(r'\b(axiom|sorry|admit|sorryAx|unsafe|set_option)\b', source)
    names = re.findall(r'^theorem (\w+)', source, re.M)
    assert 0 < len(names) == len(set(names))
    assert names == re.findall(r'^#print axioms (\w+)', source, re.M)
    proc = subprocess.run(
        ['elan', 'run', version, 'lean', '-j1', '-DwarningAsError=true', 'Audit.lean'],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    records = re.findall(r"'Observer201\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    records.extend((n, '') for n in re.findall(
        r"'Observer201\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(n for n, _ in records) == sorted(names)
    for name, axes in records:
        assert not axes or set(axes.split(', ')) <= {
            'propext', 'Classical.choice', 'Quot.sound'}, name
    print(f'Lean        {len(names)} declarations, v4.32.0, one thread, standard axioms')


def eq(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def le(x, y, tol=3e-10):
    lhs, rhs = np.asarray(x), np.asarray(y)
    assert np.all(lhs <= rhs+tol*np.maximum(1, np.abs(rhs))), (x, y)


def sign_gram(A):
    A = np.clip(A, -1, 1)
    A = np.where(abs(A) >= 1-1e-14, np.sign(A), A)
    return np.arcsin(A)*2/np.pi


def feature(pi, A):
    eq(np.diag(A), 1)
    p, U = np.linalg.eigh(np.sqrt(np.outer(pi, pi))*A)
    le(-1e-12, p)
    F0 = U[:, ::-1]*np.sqrt(np.maximum(0, p[::-1]))/np.sqrt(pi[:, None])
    C = (F0.T*pi)@F0
    eq(F0@F0.T, A)
    eq(C, np.diag(p[::-1]))
    return F0, p[::-1]


def transfer(seed, rate, N):
    f = np.array(seed, float)
    P = np.outer(f, f)/(f@f)

    def S(t):
        return P+(np.eye(len(f))-P)*rate**t

    steps = S(N)
    K = np.trace(steps)
    d = np.diag(steps)
    pi = d/K
    A = steps/np.sqrt(np.outer(d, d))
    R = np.trace(S(N/2))/K
    tau = np.trace(S(2*N))/K**2
    eq(pi@(A**2)@pi, tau)
    le(tau, 1/K)
    le(pi@A@pi, 1/K)
    le((K*R**2)**(-1), tau)
    le((A**2)@pi, 1/K)
    return S, pi, A, K, R


def circle(seed, rate, N):
    S, pi, A, K, R = transfer(seed, rate, N)
    n = len(seed)
    states = np.array(list(product(range(n), repeat=N)), int)
    edges = S(1)[states, np.roll(states, -1, axis=1)]
    mu = edges.prod(axis=1)/K
    J = np.eye(n)[states[:, 0]]
    eq(mu.sum(), 1)
    eq(mu@J, pi)
    m = len(states)
    # Random-scan heat bath on the entire enumerated loop.
    H = np.zeros((m, m))
    for j in range(N):
        u, v = states[:, j-1], states[:, (j+1) % N]
        for k in range(n):
            mask = S(1)[u, k]*S(1)[k, v]/S(2)[u, v]
            changed = np.arange(m)+(k-states[:, j])*n**(N-j-1)
            H[np.arange(m), changed] += mask/N
    eq(H.sum(axis=1), 1)
    eq(mu[:, None]*H, mu*H.T)
    sym = np.sqrt(mu[:, None]/mu)*(np.eye(m)-H)
    vals, vecs = np.linalg.eigh(sym)
    le(-1e-12, vals)
    eq((vecs*vals)@vecs.T, sym)
    # t is dimensionless. The toy jump evolution has rate one in these units.
    def branches(t):
        return ((vecs*np.exp(-t*vals))@(vecs.T@(np.sqrt(mu[:, None])*J))
                /np.sqrt(mu[:, None]))

    def D(t):
        return ((J.T*mu)@branches(t))/pi[:, None]

    for t in (.03, .65, 1.8, 4.2):
        term = np.exp(-t)*J
        U = term.copy()
        for k in range(1, 64):
            term = t/k*(H@term)
            U += term
        eq(U, branches(t), 2e-9)
        eq(D(t)@np.ones(n), 1)
        eq(pi[:, None]*D(t), pi*D(t).T)
        eq((branches(.31*t).T*mu)@branches(.69*t), pi[:, None]*D(t))
        le(0, np.linalg.eigvalsh(pi[:, None]*D(t)-np.outer(pi, pi)))
    assert np.max(abs(D(.8)@D(.8)-D(1.6))) > 1e-9
    # Conditional on X alone, the common-root replication law need not factor.
    actual = np.einsum('s,su,sv,sw->uvw', mu, J, branches(2), branches(2))
    sliced = np.einsum('u,uv,uw->uvw', pi, D(2), D(2))
    assert np.max(abs(actual-sliced)) > 1e-8
    eq(actual.sum(axis=1), sliced.sum(axis=1))
    return S, pi, A, K, R, mu, J, branches, D


def capped_nearest(pi, A, M):
    n = len(pi)
    out = np.zeros_like(A)
    for x in range(n):
        for decoys in product(range(n), repeat=M):
            row = np.array(decoys)
            w = row[np.argmax(A[x, row])]
            out[x, w] += np.prod(pi[row])
    z = out/pi
    eq(z@pi, 1)
    le(z, M)
    for x, w in product(range(n), repeat=2):
        less = pi[A[x] < A[x, w]].sum()
        same = pi[A[x] == A[x, w]].sum()
        eq(z[x, w], ((less+same)**M-less**M)/same)
    return z


def margin(pi, P, V, z):
    r = z@pi
    a = (np.diag(r)-z*pi)/2
    k = a@V@a.T
    w = (P-pi)@a@V
    m = (np.diag(w)[:, None]-w)/2
    value = ((pi[:, None]*(P-pi))*k).sum()
    eq((pi[:, None]*z*m*pi).sum(), value, 1e-9)
    le(-1e-11, value)
    le(value, pi@r)
    return value, m, a, k


def scalar_floor(pi, D, A, K, z, q, a, c, n, cap):
    V = sign_gram(A)
    p = pi@z@pi
    le(z, 1/q)
    le(z@pi, 1)
    Q, m, h, k = margin(pi, D(c), V, z)
    h0 = p**(n+1)*cap**(-n)
    le(h0, (pi*(z@pi))@np.diag(D(a)@A))
    use = h0-4/(q*K)
    short = ((pi[:, None]*(D(a)-pi))*(h@V)).sum()
    le(use/4, short)
    Q2 = margin(pi, D(2*a), V, z)[0]
    le(short**2, Q2)
    theta = max(1, c/(2*a))
    le(p*(Q2/p)**theta, Q)
    le(p*(max(0, use)**2/(16*p))**theta, Q)
    return use, Q


def scalar_checks(tables):
    trials = nonzero = 0
    for S, pi, A, K, R, mu, J, branches, D in tables:
        a = 2**-25
        n = 20
        cap = (pi[:, None]*D(a)*A**(-1/n)).sum()
        for M in (1, 2, 3):
            z = capped_nearest(pi, A, M)
            for c in (.93*a, 2*a, 5*a, .1, .3, 1.1):
                scalar_floor(pi, D, A, K, z, 1/M, a, c, n, cap)
                trials += 1
    # A larger refresh chain gives nonvacuous floors. Use its exact
    # short inverse moment here.
    for states in (14, 21, 35):
        S, pi, A, K, R = transfer(RNG.uniform(1, 3, states), .9999, 16)
        for rate in (.3, .6, 1.4):
            def D(t):
                g = np.exp(-t*rate)
                return g*np.eye(states)+(1-g)*pi
            a, n = .008, 20
            cap = (pi[:, None]*D(a)*A**(-1/n)).sum()
            for q in (.5, .8, .97):
                for c in (.002, .01, .03, .06, .18):
                    z = np.ones_like(A)*RNG.uniform(.985, 1)
                    res, _ = scalar_floor(pi, D, A, K, z, q, a, c, n, cap)
                    nonzero += int(res > 0)
                    trials += 1
    assert nonzero >= 90
    print(f'Kernels     {len(tables)} full loops, {trials} weighted lag checks'
          f' ({nonzero} positive floors)')


def planar_signs(angles):
    # Integrate the public Gaussian direction exactly over angular sectors.
    bins = sorted({0., 2*np.pi, *((angles+np.pi/2) % (2*np.pi)),
                   *((angles+3*np.pi/2) % (2*np.pi))})
    probs, code = [], []
    for left, right in zip(bins[:-1], bins[1:]):
        if right-left < 1e-14:
            continue
        probs.append((right-left)/(2*np.pi))
        code.append(np.sign(np.cos((left+right)/2-angles)))
    P, B = np.array(probs), np.array(code).T
    eq(P.sum(), 1)
    A = np.cos(angles[:, None]-angles)
    eq((B*P)@B.T, sign_gram(A))
    return P, B, A


def individual_trials():
    count = 0
    for n in (3, 4, 5):
        angles = np.linspace(0., 1.2, n)
        P, B, A = planar_signs(angles)
        pi = RNG.uniform(.5, 2, n)
        pi /= pi.sum()
        for M in (1, 2, 3, 4):
            z = capped_nearest(pi, A, M)
            for c in (.04, .6, 1.5):
                D = np.exp(-c)*np.eye(n)+(1-np.exp(-c))*pi
                Q, _, a, _ = margin(pi, D, sign_gram(A), z)
                bits = np.zeros((n, B.shape[1], 2))
                # Average the randomized report directly over all w, x', w'.
                for x, w, xp, wp in product(range(n), repeat=4):
                    weight = z[x, w]*pi[w]*pi[xp]*z[xp, wp]*pi[wp]
                    avg = (B[x]-B[w]-B[xp]+B[wp])/4
                    bits[x, :, 0] += weight*(1+avg)/2
                    bits[x, :, 1] += weight*(1-avg)/2
                eq(bits.sum(axis=-1), 1)
                eq(pi@bits[:, :, 0], .5)
                eq(bits[:, :, 0]-bits[:, :, 1], (a@B-pi@a@B)/2)
                raw = np.einsum('u,uv,uih,vik,i->hk', pi, D, bits, bits, P)
                delta = np.trace(raw)-.5
                eq(delta, Q/8)
                eq(raw, .25+np.array([[1., -1.], [-1., 1.]])*delta/2)
                cost = (raw*np.log(raw*4)).sum()
                le(2*delta**2, cost)
                le(cost, 4*delta**2)
                count += 1
    print(f'Bits        {count} exact sector and decoy-pool averages')


def minimizer(pi, P, V, p, q):
    n = len(pi)
    row = np.kron(np.eye(n), pi[None, :])
    mass = np.outer(pi, pi).ravel()
    def cost(v):
        z = v.reshape(n, n)
        r = (np.diag(z@pi)-z*pi)/2
        w = (P-pi)@r@V
        return np.sum(pi[:, None]*w*r)
    def grad(v):
        z = v.reshape(n, n)
        r = (np.diag(z@pi)-z*pi)/2
        w = (P-pi)@r@V
        return mass*(np.diag(w)[:, None]-w).ravel()
    res = minimize(cost, np.full(n*n, p), method='SLSQP', jac=grad,
                   bounds=[(0, 1/q)]*(n*n), options={'ftol': 2e-14, 'maxiter': 1200},
                   constraints=[{'type': 'eq', 'fun': lambda v: mass@v-p,
                                 'jac': lambda v: mass},
                                {'type': 'ineq', 'fun': lambda v: 1-row@v,
                                 'jac': lambda v: -row}])
    assert res.success, res.message
    z = res.x.reshape(n, n)
    le(z@pi, 1)
    le(z, 1/q)
    eq(pi@z@pi, p)
    val, m, _, _ = margin(pi, P, V, z)
    eq(val, res.fun)
    return z, val, m


def dual_oracle(pi, m, p, q):
    # Independent exact linear oracle up to the floating-point ordering.
    remaining, slots = p, pi.copy()
    mass = np.zeros_like(m)
    for i, j in sorted(product(range(len(pi)), repeat=2), key=lambda ij: m[ij]):
        used = min(remaining, slots[i], pi[i]*pi[j]/q)
        mass[i, j] = used
        slots[i] -= used
        remaining -= used
    eq(remaining, 0)
    le(mass.sum(axis=1), pi)
    return (m*mass).sum()


def minimizers(tables):
    checks = positive = flats = 0
    defect = 0.
    for S, pi, A, K, R, mu, J, branches, D in tables:
        for c in (.1, .75, 1.4):
            P = D(c)
            for p, q in ((.4, .7), (.55, .83), (.9, .945), (.98, .965)):
                z, val, m = minimizer(pi, P, sign_gram(A), p, q)
                dual = dual_oracle(pi, m, p, q)
                le(dual, val, 1e-9)
                defect = max(defect, val-dual)
                if dual > 1e-8:
                    positive += 1
                    t = .97*dual/p
                    bad = ((m < t)@pi) >= q
                    le(pi@bad, p-1e-10, 1e-12)
                    for i in np.where(~bad)[0]:
                        TV = np.maximum(P[i]-pi, 0.).sum()
                        le(t/4, TV)
                        le(t/8, P[i][np.log(P[i]/pi) >= t/8].sum())
                checks += 1
    assert positive >= 10 and defect < 3e-7, (positive, defect)
    for k in (1, 2, 3, 5, 8):
        pi = np.full(2*k, 1/(2*k))
        V = np.kron(np.eye(k), np.ones((2, 2)))
        for stay in (.1, .57, 1.):
            P = np.kron(np.eye(k), np.array([[stay, 1-stay], [1-stay, stay]]))
            # Ensure the within-label walk is a reversible positive compression.
            P = P@P.T
            for p, q in product((.13, .49, .93, 1.), (.22, .41, .78, 1.)):
                d1 = min(k*p, 1/q)
                d0 = 0 if k == 1 else (p-d1/k)/(1-1/k)
                z = d0+(d1-d0)*V
                eq(z@pi, p)
                le(z, 1/q)
                val, m, _, _ = margin(pi, P, V, z)
                expected = 0 if k == 1 else max(p-1/(k*q), 0)**2/(4*(1-1/k))
                eq(val, expected)
                eq(dual_oracle(pi, m, p, q), expected)
                flats += 1
    print(f'Minimax     {checks} quadratic programs ({positive} strict margins),'
          f' dual gap <= {defect:.2g}, {flats} plateau optima')



def true_codes():
    # Full conditional endpoint rows are integrated before any code comparison.
    checked = assignments = 0
    for n in (3, 4):
        pi = np.arange(1., n+1)
        pi /= pi.sum()
        public, patterns, A = planar_signs(np.linspace(0., 1.45, n))
        for c in (.1, .5):
            P = np.exp(-c)*np.eye(n)+(1-np.exp(-c))*pi
            z, val, m = minimizer(pi, P, sign_gram(A), .93, .86)
            assert val > 1e-4
            a = (np.diag(z@pi)-z*pi)/2
            conditional = (P-pi)@a@patterns/2
            exact = (conditional*public)@patterns.T
            eq(m, np.diag(exact)[:, None]-exact)
            for r in (1, 2, 3):
                rank_miss = 0.
                levels = .15, .3, .58
                mass = np.zeros((len(levels), 3))
                for ids in product(range(len(public)), repeat=r):
                    iid = np.array(ids)
                    probs = np.prod(public[iid])
                    X = patterns[:, iid]
                    C = conditional[:, iid]
                    same = np.all(X[:, None] == X[None], axis=-1)
                    labels = same@pi
                    for code in product((-1, 1), repeat=r):
                        y = np.array(code)
                        P_y = np.prod((1+C*y)/2, axis=1)
                        joint = P_y*pi
                        Jxy, Pm = same@joint, joint.sum()
                        info = np.log(Jxy/(Pm*labels))
                        le(info, -np.log(labels))
                        score = X@y
                        rank = (score[None, :] >= score[:, None])@pi
                        raw = np.log(P_y/Pm)
                        for u, t in enumerate(levels):
                            event = rank <= t
                            le(pi@event, t)
                            wrong = info < -np.log(t)*.5
                            le(joint@(event & wrong), Pm*math.sqrt(t))
                            le(joint@(event & (raw < -np.log(t)*.5)), Pm*math.sqrt(t))
                            mass[u] += probs*np.array([joint@event, Pm*(pi@event),
                                                       joint@(event & wrong)])
                        rank_miss += probs*joint.sum()
                        assignments += 1
                eq(rank_miss, 1)
                le(mass[:, 1], levels)
                le(mass[:, 2], np.sqrt(levels))
                checked += 1
    print(f'Codes       {checked} experiments, {assignments} public-word pairs and tie ranks')


def exact_positives():
    count = 0
    for n in (2, 3, 4, 7):
        for step in (F(1, 4), F(7, 8), F(99, 100)):
            for q in (F(1, 2), F(1, 3), F(7, 8), F(1)):
                pi = np.full(n, F(1, n), dtype=object)
                P = step*np.eye(n, dtype=object)+(1-step)*pi
                d = min(F(1, q), n)
                off = (n-d)/(n-1)
                z = off+(d-off)*np.eye(n, dtype=object)
                assert all(z@pi == 1)
                h = (np.eye(n, dtype=object)-z*pi)/2
                A = np.eye(n, dtype=object)
                Q = ((P-pi)*pi[:, None]*(h@A@h.T)).sum()
                assert Q == step*(1-F(d, n))**2/4/(1-F(1, n))
                for bit in product((1, -1), repeat=n):
                    b = np.array(bit, dtype=object)
                    g = h@b
                    u = (g-pi@g)/2
                    assert pi@u == 0
                    joint = np.array([[F(0) for _ in range(2)] for _ in range(2)], object)
                    for i, j in product(range(2), repeat=2):
                        joint[i, j] = pi@(((1+(-1)**i*u)/2)*(P@((1+(-1)**j*u)/2)))
                    assert joint.trace()-F(1, 2) == pi@(g*(P@g-pi@g))/8
                    count += 1
    print(f'Rational    {count} exact balanced-pair distributions')


def projected_tables():
    count = 0
    mixed_signs = 0
    for seed, rate in (([2, 1, 3], .83), ([1, 4, 2, 5], .94), ([2, 3, 4, 1, 5], .9)):
        S, pi, A, K, R = transfer(seed, rate, 12)
        F0, p = feature(pi, A)
        n = len(pi)
        C = np.diag(p)
        # A second physical kernel with arbitrary nonnegative Gram coordinates
        # checks the negative residual entries, not just diagonal plus rank one.
        for modify in (False, True):
            if modify:
                tmp = RNG.uniform(.01, 1, (n, n))+.3*np.eye(n)
                tmp /= np.linalg.norm(tmp, axis=1, keepdims=True)
                A = tmp@tmp.T
                F0, p = feature(pi, A)
                C = np.diag(p)
            prev = 2.
            gains = []
            for m in range(5):
                sums = np.zeros(6)
                phi = np.zeros_like(A)
                removed = np.zeros_like(A)
                for seq in product(range(n), repeat=m):
                    refs = np.array(seq, int)
                    prob = np.prod(pi[refs])
                    V = np.eye(n)
                    for j in seq:
                        v = V@F0[j]
                        if v@v > 1e-20:
                            V -= np.outer(v, v)/(v@v)
                    res = F0@V@F0.T
                    via_gram = A-A[:, refs]@np.linalg.pinv(A[np.ix_(refs, refs)],
                                                            rcond=1e-11)@A[refs]
                    eq(res, via_gram, 4e-8)
                    loss = float(np.trace(C-V@C))
                    le(loss, p[:m].sum())
                    hs = pi@(res*res)@pi
                    eq(hs, np.sum((V@C@V)**2))
                    diagonal = np.maximum(0., p*np.diag(V))
                    le(diagonal@diagonal, hs)
                    le(diagonal.sum()**3, (diagonal@diagonal)*np.sqrt(diagonal).sum()**2)
                    eq(diagonal.sum(), 1-loss)
                    a2 = np.maximum(0., np.diag(res))
                    raw_gain = np.einsum('ij,j,ij->i', F0@V, p, F0@V)
                    eq(pi@raw_gain, hs)
                    gain = pi@np.divide(raw_gain, a2, out=np.zeros(n), where=a2 > 1e-10)
                    le(hs, gain)
                    prod = np.outer(a2, a2)
                    unit = np.divide(res, np.sqrt(prod), out=np.zeros_like(res),
                                     where=prod > 1e-14)
                    M = prod*sign_gram(unit)**2
                    le(res**2/4, M)
                    le(M, res**2)
                    le(A**2/8-(A-res)**2/4, M)
                    le(np.diag((A-res)**2)@pi, loss)
                    if len(refs):
                        le(a2, 1-np.max(A[:, refs]**2, axis=1))
                    mixed_signs += int(res.min() < -1e-6)
                    phi += prob*M
                    removed += prob*(A-res)**2
                    sums += prob*np.array([1, loss, hs, gain, pi@M@pi,
                                                  pi@np.sqrt(a2)])
                    count += 1
                eq(sums[0], 1)
                le(sums[2], prev)
                le(sums[2]*(m+1), p[:m+1].sum())
                le(sums[4], 1/(m+1))
                le(sums[5]**6, np.sqrt(p).sum()**2/(m+1))
                le(A**2/8-removed/4, phi)
                prev = sums[2]
                if gains:
                    eq(sums[1], sum(gains))
                gains.append(sums[3])
                for b in (.01, .3, .98):
                    D = b*np.eye(n)+(1-b)*pi
                    le(np.sum(pi[:, None]*D*removed), p[:m].sum())
                    for q in (.6, .9):
                        z = np.full_like(A, .9)
                        val, _, a, _ = margin(pi, D, phi, z)
                        short = (pi[:, None]*(D-pi)*(a@phi)).sum()
                        cap = (pi[:, None]*D*A**(-.05)).sum()
                        lower = .9**41/cap**40/16-p[:m].sum()/8-1/(q*(m+1))
                        le(lower, short)
                        Q2 = margin(pi, D@D, phi, z)[0]
                        le(short**2, Q2)
        for alpha in (.01, 1/3, .5, 1, 2):
            _, p = feature(pi, S(12)/np.sqrt(np.outer(np.diag(S(12)), np.diag(S(12)))))
            e = -np.log((p**(1+alpha)).sum())/alpha
            other = ((1+alpha)*np.log(K)-np.log(np.trace(S(12*(1+alpha)))))/alpha
            eq(e, other)
            le(np.log(K), e)
            le(e, -(p*np.log(p)).sum())
            le(e, np.log(K*R**2))
            le(np.cumsum(p), np.exp((np.log(np.arange(1, n+1))-e)*alpha/(1+alpha)))
    assert mixed_signs > 0
    print(f'Projections {count} full Gram dictionaries, {mixed_signs} signed residuals')


def coefficients(lo, a, width, degree):
    d = width/degree
    alpha = (lo-a)/d
    u = [F(0)]*(degree+1)
    coeff = F(1)
    for k in range(degree+1):
        for j in range(k+1):
            u[j] += coeff*((-1)**j)*math.comb(k, j)
        coeff *= (alpha+k)/(k+1)
    assert sum(u) == 1
    return [lo+j*d for j in range(degree+1)], u


def high(x):
    return mp.mpf(x.numerator)/x.denominator


def scalar_interpolation():
    points = solves = 0
    with mp.workdps(115):
        for lo, a, width in ((F(1), F(1, 3), F(1, 2)),
                             (F(11, 8), F(1, 7), F(1, 9)),
                             (F(2), F(1, 5), F(1, 13))):
            for degree in (1, 2, 4, 8, 16, 24):
                ss, v = coefficients(lo, a, width, degree)
                l1 = sum(map(abs, v))
                assert high(l1) <= (2*mp.e*high(1+(lo-a)/width))**degree
                decay = min(mp.log(4), high(a/(lo-a+width))/(4*mp.e))
                assert (lo-a)/lo >= F(1, 2)
                z = [high(s) for s in ss]
                aa = high(a)
                for y in range(-4, 5):
                    for t in (1, 7):
                        x = mp.mpf(10)**y*t
                        q = sum(high(w)*mp.exp(-x*s) for w, s in zip(v, z))
                        err = mp.exp(-aa*x)-q
                        assert err >= -mp.mpf('1e-45')
                        assert err <= mp.exp(-decay*degree)+mp.mpf('1e-45')
                        points += 1
                # Orthogonal projection onto the specified exponentials,
                # compared to the rational annihilator product.
                if degree <= 8:
                    gram = mp.matrix([[1/(s+r+2*aa) for s in z] for r in z])
                    col = mp.matrix([1/(s+3*aa) for s in z])
                    coef = mp.lu_solve(gram, col)
                    err2 = 1/(4*aa)-mp.fdot(col, coef)
                    exact = mp.fprod(((s-aa)/(s+3*aa))**2 for s in z)/(4*aa)
                    assert abs(err2-exact) < mp.mpf('1e-50')
                    assert mp.sqrt(2*aa*err2) >= mp.exp(-8*aa*len(z)/high(lo))/mp.sqrt(2)
                    solves += 1
                for order in (1, 3, 5, 7):
                    r0 = mp.exp(-1)
                    w = [(-r0)**(order-k)*math.comb(order, k)/(1+r0)**order
                         for k in range(order+1)]
                    assert abs(sum(map(abs, w))-1) < mp.mpf('1e-90')
                    def functional(s):
                        return sum(u*mp.exp(-s*k/high(lo)) for k, u in enumerate(w))
                    target = ((mp.exp(-aa/high(lo))-r0)/(1+r0))**order
                    assert abs(functional(aa)-target) < mp.mpf('1e-90')
                    cap = (high(width/lo)/(mp.e+1))**order
                    assert max(map(abs, map(functional, z))) <= cap
    print(f'Polynomial  {points} multipliers, {solves} independent Gram projections')


def two_sided(tables):
    rows = pair_count = 0
    for S, pi, A, K, R, mu, J, branches, D in tables:
        V = sign_gram(A)
        for c, a, width in ((F(1), F(1, 10), F(1, 5)), (F(3, 2), F(1, 7), F(1, 9))):
            for degree in (1, 2, 3):
                pos, wp = coefficients(c/2, a, width, degree)
                neg, wm = coefficients(c/2-width, a, width, degree)
                neg.reverse()
                wm.reverse()
                Bp = np.stack([branches(float(t)) for t in pos])
                Bm = np.stack([branches(float(t)) for t in neg])
                total = np.zeros((len(pi), len(pi)))
                for j, k in product(range(degree+1), repeat=2):
                    if j == k:
                        assert pos[j]+neg[k] == c
                    joint = (Bp[j].T*mu)@Bm[k]
                    eq(joint, pi[:, None]*D(float(pos[j]+neg[k])))
                    total += float(wp[j]*wm[k])*joint
                    pair_count += 1
                qp = np.einsum('i,isj->sj', np.array(wp, float), Bp)
                qm = np.einsum('i,isj->sj', np.array(wm, float), Bm)
                eq(total, (qp.T*mu)@qm, 2e-7)
                actual = np.einsum('ij,jk,ik->i', qp, V, qm)
                avg = branches(float(a))
                short = np.einsum('ij,jk,ik->i', avg, V, avg)
                eq(mu@actual, (V*total).sum(), 5e-7)
                le(0, short)
                le(0, mu@short)
                eta = float(a)/(4*math.e*float(c/2-a+width))
                le(mu@abs(short-actual), 2*np.exp(-eta*degree))
                eq((mu@avg)@V@(mu@avg), pi@V@pi)
                le(pi@V@pi, 1/K)
                le(mu@(short**(-1/20)), (2**(1/20))*
                   np.sum(pi[:, None]*D(float(2*a))*A**(-1/20)))
                rows += 1
    print(f'Branches    {rows} two-column filters, {pair_count} exact common-root pairs')



def torus_control():
    count = 0
    # Explicit low-dimensional test of the dual-code lattice, using its
    # exact subspace C={(x,3x)} over F_67.
    prime = 67
    basis = np.array([[1., 3.], [0., prime]])/math.sqrt(prime)
    eq(np.linalg.det(basis), 1.)
    complement = np.eye(2)-1e-3*basis.T@basis
    freqs = [*basis]
    weights = [1e-3, 1e-3]
    v = np.array([1., np.sign(complement[0, 1])])*math.sqrt(prime)
    c = abs(complement[0, 1])/prime
    weights.append(c)
    freqs.append(v)
    complement -= c*np.outer(v, v)
    for j in (0, 1):
        freqs.append(np.eye(2)[j]*math.sqrt(prime))
        weights.append(complement[j, j]/prime)
    assert min(weights) > 0
    weights = np.array(weights)
    freqs = np.array(freqs)
    eq((freqs.T*weights)@freqs, np.eye(2))
    inv = np.linalg.inv(basis)
    eq(freqs@inv, np.rint(freqs@inv))
    vectors = np.indices((121, 121)).reshape(2, -1).T-60
    dual, primal = vectors@basis, vectors@inv.T
    where = np.any(vectors != 0, axis=1)
    scaled = np.sum(dual[where]**2, axis=1)
    le(2/64, scaled.min())
    # Independent Fourier and spatial sums at arbitrary shifts.
    t0 = 1/(16*np.pi)
    for t in (t0/2, t0, 2*t0, 4*t0):
        for x in ([0., 0.], [.03, .05], [-.11, .07]):
            spec = np.sum(np.exp(-4*np.pi**2*t*np.sum(dual**2, axis=1)
                                 +2j*np.pi*dual@x))
            spatial = np.exp(-np.sum((primal+x)**2, axis=1)/(4*t)).sum()/(4*np.pi*t)
            eq(spec, spatial, 1e-7)
            count += 1
    for c in (256, 512, 1024):
        actual = np.exp(-8*np.pi**2*t0*c*scaled).sum()
        estimate = sum(math.exp(2*(math.log(2*j+3)-np.pi*c*j*j/128))
                       for j in range(1, 30))
        upper = 2*np.exp(-np.pi*c*2/256)
        assert actual < estimate < upper
        count += 1
    # A unit circle embedded in R^2, evaluated by FFT and by a separate
    # finite Fourier-Bessel series. Check half- and full-circle convergence.
    grid = 8192
    xs = np.arange(grid)/grid
    h = (1-np.cos(2*np.pi*xs))/(2*np.pi**2)
    final = {}
    for N in (32, 128, 512, 2048):
        f = np.exp(-N*h/(4*t0))
        spec = np.real(np.fft.fft(f)/f.sum())
        for t in (.5, 1):
            T = int(N*t)
            k = (spec**T).sum()
            target = sum(math.exp(-4*np.pi**2*t*t0*j*j) for j in range(-50, 51))
            err = abs(k-target)
            if t in final:
                le(err, .35*final[t])
            final[t] = err
            count += 1
        with mp.workdps(50):
            vk = mp.mpf(N)/(8*mp.pi**2*t0)
            for k in (1, 2, 4, 9):
                eq(spec[k], float(mp.besseli(k, vk)/mp.besseli(0, vk)))
                count += 1
    # Invariance of the full-circle derivative and diagonal mobility.
    for N in (4, 7, 19):
        x = RNG.random(N)
        def energy(y):
            z = y-np.roll(y, -1)
            return N/(4*t0)*np.sum((1-np.cos(2*np.pi*z))/(2*np.pi**2))
        eq(energy(x), energy(x+.181))
        grad = np.array([(energy(x+v*1e-5)-energy(x-v*1e-5))/(2e-5)
                         for v in np.eye(N)])
        le(abs(grad.sum()), 2e-7)
        H = np.ones((N, N))/N
        eq(H@H, H)
        eq((2*t0/N)*N**2*H, 2*t0*np.ones((N, N)))
        count += 1
    print(f'Compact     {count} dual lattice, angular kernel and mobility checks')


def maxwell():
    nodes, weights = roots_hermitenorm(220)
    weights /= np.sqrt(2*np.pi)
    count = bands = 0
    for Q, c in product((.8, 1.3, 1.9, 2.2, 4., 7.), (.0005, .05, .5, 2.)):
        rho = 1/np.cosh(Q/2)
        jj = np.arange(-180, 181)
        d = Q**2+4*np.pi**2*jj**2
        limit = np.sum(np.exp(-c*d)/d)*(2*Q*np.tanh(Q/2))
        assert 0 < limit < 1
        for N in (64, 128, 512):
            lam = 4*np.sinh(Q/(2*N))**2+4*np.sin(np.pi*np.arange(N)/N)**2
            lag = (np.exp(-c*N**2*lam)/lam).sum()/(1/lam).sum()
            le(abs(lag-limit), 30/N**2)
            osc = 2*np.cosh(Q/N)*np.eye(N)
            osc -= np.roll(np.eye(N), 1, axis=1)+np.roll(np.eye(N), -1, axis=1)
            if N <= 128:
                C = np.linalg.inv(osc)
                eq(C[0, N//2]/C[0, 0], rho, 1e-9)
                vv, U = np.linalg.eigh(osc)
                phase = (U*np.exp(-c*N**2*vv))@U.T
                eq((phase@C)[0, 0]/C[0, 0], lag, 2e-9)
            for r in (lag, 0):
                f = rho**2*(1-r)/(4*(1-rho**2))
                actual = np.sum(weights*np.exp(-f*nodes**2))
                eq(actual, (1+2*f)**(-.5))
                le(-np.log(actual), -np.log1p(-np.exp(-Q))+np.log1p(np.exp(-Q)))
                count += 1
    for T, c in product((32, 64, 128, 256), (.1, .8, 3.)):
        qs = 8*np.pi*np.sqrt((np.arange(-T//32, T//32+1)/T)**2+1/32**2)
        lag = []
        for Q in qs:
            j = np.arange(-40, 41)
            d = Q**2+4*np.pi**2*j**2
            lag.append(np.sum(np.exp(-c*d)/d)*2*Q*np.tanh(Q/2))
        assert min(lag) > 0
        rho = 1/np.cosh(qs/2)
        x = rho**2/(2*(1-rho**2))
        log_gain = 3*np.sum(np.log1p(x)-np.log1p(x*(1-np.array(lag))))
        assert log_gain > 0
        bands += 1
    print(f'Maxwell     {count} real-space and Hermite tests, {bands} positive mode bands')


def recursive_reports(tables):
    # Exact finite pool law, including coin randomization and fallback.
    discrete = steps = strict = 0
    for length, M, t in product((1, 3, 6), (1, 2, 3), (F(1, 5), F(1, 10))):
        h = []
        pi = [F(1, 7), F(2, 7), F(4, 7)]
        for b in (F(-1, 4), F(1, 8), F(3, 4)):
            a = (2+b)/4
            assert 2*a-2*(1-a) == b
            threshold = int(length*(1+t)/2)
            h.append(sum(math.comb(length, k)*a**k*(1-a)**(length-k)
                         for k in range(threshold+1)))
        first = [F(0)]*4
        for words in product(range(3), repeat=M):
            prob = math.prod(pi[k] for k in words)
            for k in words:
                first[k] += prob*h[k]
                prob *= 1-h[k]
            first[-1] += prob
        g = sum(p*v for p, v in zip(pi, h))
        assert first[-1] == (1-g)**M
        for k in range(3):
            assert first[k] == pi[k]*h[k]*sum((1-g)**i for i in range(M))
        discrete += 1

    def accept(b, t, M):
        length = math.ceil(8*t**(-2)*math.log(2*M/t))
        threshold = math.floor(length*(1+t)/2)
        val = betainc(length-threshold, threshold+1, (2-b)/4)
        le(np.where(b < t, 1-val, 0), t/(2*M))
        le(np.where(b > 3*t, val, 0), t/(2*M))
        return val

    for S, pi, A, K, R, mu, J, branches, D in tables:
        for q, t, gram in ((.75, .05, sign_gram(A)),
                           (.64, .025, sign_gram(A)**2)):
            M = math.ceil(2/q)
            P = D(.03)
            z = np.zeros_like(A)
            qprev = 0.
            for j in range(1, math.ceil(1/t)+1):
                m = margin(pi, P, gram, z)[1]
                bad = pi@(((m < t)@pi) >= q)
                h = accept(m, t, M)
                g = h@pi
                trial = h*sum((1-g)**l for l in range(M))[:, None]
                eq(trial@pi, 1-(1-g)**M)
                le(trial, M)
                le(.5*bad, pi@trial@pi)
                cross = (pi[:, None]*pi*trial*m).sum()
                le(cross, 4*t)
                qtrial = margin(pi, P, gram, trial)[0]
                z = ((j-1)*z+trial)/j
                qnow = margin(pi, P, gram, z)[0]
                eq(qnow*j*j, (j-1)**2*qprev+2*(j-1)*cross+qtrial, 5e-9)
                le(qnow, 4*t*(1-1/j)+1/j)
                qprev = qnow
                steps += 1

    # Nonvacuous thresholds in a permutation-invariant finite model.
    # Centered kernel rho*(I-Pi), transition Pi+b*(I-Pi).
    for k, b, rho, q in product((48, 129), (.75, .98), (.81, .9), (.4, .9)):
        p, t = .48, .0025
        M = math.ceil(2/q)
        minimum = rho*b*max(0., p-M/k)**2/(4*(1-1/k))
        assert minimum > 5*t
        beta = full = bad_total = 0.
        end = math.ceil(1/t)
        for j in range(1, end+1):
            score = b*rho*beta/4
            is_bad = (1 if score < t else 1/k) >= q
            bad_total += is_bad
            diagonal, other = accept(np.array([0., score]), t, M)
            g = diagonal/k+other*(1-1/k)
            weight = sum((1-g)**i for i in range(M))
            mass = g*weight
            le(.5*is_bad, mass)
            le(other*weight*(1-1/k)*score, 4*t)
            full += mass
            beta = ((j-1)*beta+other*weight)/j
            value = b*rho*beta**2*(1-1/k)/4
            le(value, 4*t*(1-1/j)+1/j)
        assert value <= 5*t and full/end < p and bad_total/end < 2*p
        strict += 1
    print(f'Recursive   {discrete} exact first hits, {steps} finite updates,'
          f' {strict} strict-threshold experiments')


def posterior_tables():
    # Independent private randomness on both sides of a compressed chain.
    trials = strict = exact = 0
    for n in (2, 3, 4):
        start = np.arange(1., n+2)
        start /= start.sum()
        G = np.array(list(product((-1., 1.), repeat=2))[:n])/math.sqrt(2)
        for leak in (.12, .31):
            A = np.eye(n)[np.arange(n+1) % n]*(1-leak)+leak/n
            pi = start@A

            def compressed(t):
                P = np.eye(n+1)*np.exp(-t)+(1-np.exp(-t))*start
                return ((start[:, None]*A).T@P@A)/pi[:, None]

            assert np.linalg.norm(compressed(.2)@compressed(.2)-compressed(.4)) > .01
            a, c = .1, .49
            D = compressed(c)
            for r in (1, 2, 3, 4):
                outcomes = np.array(list(product(range(n), repeat=r)))
                transition = D[:, outcomes].prod(axis=2)
                weights = pi@transition
                likelihood = transition/weights
                for q in (.38, .75, .99):
                    good = likelihood < 1/q
                    h = likelihood*good
                    z = (h*weights)@h.T
                    eq(z, z.T)
                    le(z, 1/q)
                    le(z@pi, 1)
                    bad_mass = pi@(weights@h.T)
                    le(bad_mass**2, pi@z@pi)
                    Q, _, base, _ = margin(pi, D, G@G.T, z)
                    B = base@G
                    eq(pi@B, 0)
                    pred = D@B
                    empirical = B[outcomes].mean(axis=1)
                    error = np.sum(pi[:, None]*transition*np.sum(
                        (pred[:, None]-empirical)**2, axis=-1))
                    eq(error, pi@(np.sum(B**2, axis=1)-np.sum(pred**2, axis=1))/r)
                    le(error, 1/r)
                    diff = G[:, None]-G
                    score = (diff*(pred[:, None]-pred)).sum(axis=-1)/4
                    eq(Q, np.einsum('y,iy,jy,ij,i,j->', weights, h, h, score, pi, pi))
                    le(Q, 1/math.sqrt(r))
                    short = np.sum(pi[:, None]*B*(compressed(a)@G))
                    Q2 = margin(pi, compressed(2*a), G@G.T, z)[0]
                    le(short**2, Q2)
                    le(Q2**(c/(2*a)), Q)
                    trials += 1

    # Strict posterior contradictions in a two-letter model. All terms
    # are rational, with binomial counts collecting identical transcripts.
    for b, q, r in product((F(4, 5), F(9, 10)), (F(19, 20), F(49, 50)), (128, 160)):
        p = F(9, 10)
        Qmin = b*(p-1/(2*q))**2
        assert r*Qmin**2 > 1
        a, d = (1+b)/2, (1-b)/2
        diag = off = fail = 0
        for j in range(r+1):
            x, y = a**j*d**(r-j), d**j*a**(r-j)
            w = math.comb(r, j)*(x+y)/2
            u = 2*x/(x+y)
            v = 2*y/(x+y)
            u *= (u < 1/q)
            v *= (v < 1/q)
            diag += w*u*u
            off += w*u*v
            fail += w*(u+v)/2
        assert fail**2 <= (diag+off)/2 < p and diag <= 1/q
        assert r*(b*off**2/4)**2 <= 1
        strict += 1

    for n, b in product((2, 3), (F(0), F(4, 5))):
        pi = [F(i+1, n*(n+1)//2) for i in range(n)]
        joint = {(x, y): pi[x]*((1-b)*pi[y]+b*(x == y))
                 for x, y in product(range(n), repeat=2)}
        for r, M in ((1, 2), (2, 3), (2, 4)):
            outcomes = list(product(range(n), repeat=r))
            backup = {z: math.prod(pi[k] for k in z) for z in outcomes}
            for x in range(n):
                retained = dict.fromkeys(outcomes, F(0))
                miss = F(0)
                for batch in product(joint, repeat=M):
                    prob = math.prod(joint[pair] for pair in batch)
                    word = tuple(y for key, y in batch if key == x)[:r]
                    if len(word) < r:
                        miss += prob
                    else:
                        retained[word] += prob
                fail = sum(math.comb(M, j)*pi[x]**j*(1-pi[x])**(M-j) for j in range(r))
                assert fail == miss <= 2**r*(1-pi[x]/2)**M
                for z in outcomes:
                    prior = math.prod(joint[x, y]/pi[x] for y in z)
                    assert retained[z] == (1-fail)*prior
                    if not b:
                        assert retained[z]+miss*backup[z] == backup[z]
                exact += 1
    print(f'Posterior   {trials} compressed tables, {strict} strict rational tails,'
          f' {exact} exact sorted experiments')


def marked_branches(tables):
    tests = nonzero = 0
    for S, pi, A, K, R, mu, J, branches, D in tables:
        F0, _ = feature(pi, A)
        n = len(pi)
        # Arbitrary bounded features with E||B(x)||^2 <= phi(x).
        phi = np.linspace(.09, .78, n)
        B = F0*np.sqrt(phi[:, None])
        avg = pi@phi
        for c, q in ((.4, .98), (1.2, .7), (3., .9)):
            M = math.ceil(1/q)
            g = .5*(phi+1-(1-avg)**M)
            le(pi@g, (1+M)*avg/2)
            gate = np.column_stack((np.diag(g), 1-g))
            Fs, Ft = branches(c), D(c)
            full = (Fs.T*mu)@Fs
            sliced = (Ft.T*pi)@Ft
            eq(full, pi[:, None]*D(2*c))
            eq(sliced, pi[:, None]*(Ft@Ft))
            for r in (1, 3):
                words = np.array(list(product(range(n+1), repeat=r)))
                for rooted in (True, False):
                    matrix = (Fs if rooted else Ft)@gate
                    ext = np.prod(matrix[:, words], axis=2)
                    joint = ((J.T*mu)@ext if rooted else pi[:, None]*ext)
                    eq(joint.sum(axis=1), pi)
                    obs = joint.sum(axis=0)
                    ratio = joint/(pi[:, None]*obs)
                    h = np.where(ratio < 1/q, ratio, 0.)
                    z = (h*obs)@h.T
                    eq(z, z.T)
                    le(z@pi, 1)
                    le(z, 1/q)
                    le(float((joint*(ratio < 1/q)).sum())**2, pi@z@pi)
                    Q, _, a, _ = margin(pi, Ft, B@B.T, z)
                    H = a@B
                    eq(pi@H, 0.)
                    L = H@H.T
                    le(np.diag(L), 2*g)
                    le(pi@np.diag(L), avg)
                    f = Ft@H
                    common = Fs@H
                    defect = np.sum(mu[:, None]*(common-J@f)**2)
                    eq(defect, ((full-sliced)*L).sum())
                    eq(defect, pi@(np.sum(H*(D(2*c)@H), axis=1)-np.sum(f**2, axis=1)))
                    eq((full*(.5+L/8)).sum()-(sliced*(.5+L/8)).sum(), defect/8)
                    est = np.vstack((H/g[:, None], np.zeros(n)))
                    sample = est[words].mean(axis=1)
                    risk = np.sum(joint*np.sum((sample[None]-f[:, None])**2, axis=2))
                    mean_square = np.sum((mu[:, None]*common**2) if rooted else
                                         (pi[:, None]*f**2))
                    ideal = (pi@(np.diag(L)/g)-mean_square)/r+(defect if rooted else 0)
                    eq(risk, ideal)
                    le(Q**2, risk)
                    le(risk, 2/r+(defect if rooted else 0))
                    nonzero += int(defect > 1e-8)
                    tests += 1
    assert nonzero > 20
    print(f'Marked      {tests} full/slice conditional laws, {nonzero} strict defects')


def dictionary_fan(tables):
    tests = low = 0
    for S, pi, A, K, R, mu, J, branches, D in tables:
        n = len(pi)
        F0, p = feature(pi, A)
        c, a, w = F(1), F(1, 8), F(1, 4)
        for m in (0, 1, 2):
            for degree in (1, 2):
                tp, up = coefficients(c/2, a, w, degree)
                tm, um = coefficients(c/2-w, a, w, degree)
                tm, um = tm[::-1], um[::-1]
                wp, wm = np.array(up, float), np.array(um, float)
                W = np.abs(wp).sum()*np.abs(wm).sum()
                average = 0.
                loss = 0.
                for seq in product(range(n), repeat=m):
                    refs = np.array(seq, dtype=int)
                    pr = pi[refs].prod()
                    V = np.eye(n)
                    for j in seq:
                        r = V@F0[j]
                        if r@r > 1e-16:
                            V -= np.outer(r, r)/(r@r)
                    tail = F0@V@F0.T
                    sq = np.maximum(0., np.diag(tail))
                    base = np.outer(sq, sq)
                    corr = np.divide(tail, np.sqrt(base), out=np.zeros_like(tail),
                                     where=base > 1e-14)
                    kernel = base*sign_gram(corr)**2
                    ev, U = np.linalg.eigh(kernel)
                    Z = U*np.sqrt(np.maximum(ev, 0.))
                    eq(Z@Z.T, kernel)
                    C = (Z.T*pi)@Z
                    rhs = pi@(kernel**2)@pi
                    eq(rhs, np.trace(C@C))
                    average += pr*rhs

                    def branch_moment(ts, weights):
                        Ys = np.stack([branches(float(t))@Z for t in ts])
                        combination = np.tensordot(weights, Ys, axes=1)
                        short = (combination.T*mu)@combination
                        le(-3e-8, np.linalg.eigvalsh(C-short))
                        total = short.copy()
                        for y, coeff in zip(Ys, weights):
                            total += coeff**2*(C-(y.T*mu)@y)
                        le(-3e-8, np.linalg.eigvalsh(total))
                        return short, total, combination

                    Fp, Sp, qp = branch_moment(tp, wp)
                    Fm, Sm, qm = branch_moment(tm, wm)
                    nonrandom = np.trace(Fp@Fm)
                    le(nonrandom, rhs)
                    single = np.trace(Sp@Sm)
                    le(single, W**2*rhs, 5e-8)
                    if degree == 1:
                        def distribution(times, coefficients):
                            U0, U1 = (branches(float(t)) for t in times)
                            GZ = coefficients[0]*Z[:, None]+coefficients[1]*Z
                            GZ = GZ.reshape(n*n, n)
                            Q = ((U0.T*mu)@U1).ravel()
                            return GZ, Q
                        Ap, Pp = distribution(tp, wp)
                        Am, Pm = distribution(tm, wm)
                        eq(Pp@((Ap@Am.T)**2)@Pm, single, 1e-8)
                    for r in (1, math.ceil(W*W), 100000):
                        le((1-1/r)*nonrandom+single/r, (1+W*W/r)*rhs, 1e-7)
                    short = branches(float(a))@Z
                    M = np.sum(short**2, axis=1)
                    for t in (.01, .1):
                        le(mu@(M < 2*t), 2*np.sum(pi[:, None]*D(float(2*a))*
                                                      (kernel < 4*t)))
                        low += 1
                    loss += pr*np.sum(pi[:, None]*D(float(2*a))*(A-tail)**2)
                    tests += 1
                le(average, min(1/K, 1/(m+1)))
                le(loss, p[:m].sum())
    print(f'Dictionary  {tests} signed two-column moments, {low} short conditional tails')


def thermal_limits():
    # A high-multiplicity finite table with one nonflat weight.
    high_count = low_count = 0
    for h, z, s in product((16, 40, 257, 1024), (1.4, 2.1, 3.9), (.125, .25, .5)):
        w = np.ones(h)
        w[0] = z
        p = w/w.sum()
        Y = -np.log(p)
        L, H = -np.log(p.max()), p@Y
        R = np.sqrt(w/z).sum()/(w/z).sum()
        le(H, L+2*np.log(R))
        le(abs(H-np.log(h)), (z-1+z*np.log(z))/h)
        for u in (s, -s):
            phi = np.log(p@np.exp(u*Y))
            exact = np.log(h-1+z**(1-u))-(1-u)*np.log(h-1+z)
            eq(phi, exact)
            le(u*H, phi)
            le(abs(phi-u*np.log(h)), (z**(1-u)-1+(1-u)*(z-1))/h)
        for v in (.15, .8, 1.2):
            prob = p@(abs(Y-np.log(h)) >= v)
            le(prob*(np.cosh(s*v)-1), p@np.cosh(s*(Y-np.log(h)))-1)
        high_count += 1

    # Positive finite traces admitting a corner in their scalar pressure.
    # No axis-exchange or Wilson interpretation is used in this calculation.
    for u, T, s in product((.33, .61), (8, 32, 128), (.03, .15)):
        l = np.log(np.array([1., 8., 32.]))
        e = np.array([0., (l[1]-u)/4, (l[2]-u)/4])
        def Z(x):
            return np.logaddexp.reduce(T*(l-x*e))
        logZ = Z(4)
        Y = logZ+4*T*e
        p = np.exp(T*l-Y)
        eq(p.sum(), 1.)
        psi = lambda s: (Z(4*(1-s))-(1-s)*logZ)/T
        le(-psi(-s)/s, p@Y/T)
        le(p@Y/T, psi(s)/s)
        for sign in (-1, 1):
            a = sign*s
            x = 4*(1-a)
            comparator = np.max(l-x*e)-(1-a)*u
            le(abs(psi(a)-comparator), (2-a)*np.log(3)/T)
            eq(psi(a), np.log(p@np.exp(a*Y))/T)
            eq(comparator/a, l[1 if sign < 0 else 2])
        if T >= 128:
            assert l[1] < p@Y/T < l[2]
        low_count += 1
    print(f'Heat limit  {high_count} flat spectra, {low_count} two-slope controls')


def energy_coupling(tables):
    def ell(x):
        return 0. if x <= 0 else (1. if x >= 1 else x*(1-math.log(x)))

    populations = costs = nonvacuous = 0
    for S, pi, A, K, R, mu, J, branches, D in tables:
        F0, p = feature(pi, A)
        energy = -np.log(p)
        L = math.log(K)
        n = len(pi)
        for c, r2 in product((.015, .4, 2.1), (1, 2, 4)):
            a = c/4
            C = D(c)
            outcomes = np.array(list(product(range(n), repeat=r2)))
            trial = C[:, outcomes].prod(axis=2)
            joint = pi[:, None]*trial
            weights = joint.sum(axis=0)
            post = joint/weights
            ratio = trial/weights
            info = np.log(ratio)
            z = (ratio*weights)@ratio.T
            eq(z@pi, 1.)
            Z = z*pi
            g = post.T@F0
            w = g**2
            V = np.maximum(0., 1-w.sum(axis=1))
            risk = weights@V
            eq(risk, np.sum(pi[:, None]*Z*(1-A)))
            Q, _, mat, _ = margin(pi, C, A, z)
            eq(2*mat@F0, F0-Z@F0)
            le(4*np.sum(pi[:, None]*(mat@F0)**2), risk)
            le(Q, r2**(-.5))
            Q2 = margin(pi, D(2*a), A, z)[0]
            le(Q2, r2**(-a/c))
            e1 = np.sum(pi[:, None]*D(a)*(1-A))
            le(risk, 2*r2**(-a/(2*c))+np.sqrt(risk*e1))
            le(risk, 4*r2**(-a/(2*c))+e1)
            eq(pi@(F0**2), p)
            root_law = joint[:, :, None]*(F0[:, None, :]**2)
            eq(root_law.sum(axis=(0, 1)), p)
            gap = energy-info[:, :, None]
            loss = (root_law*np.maximum(0., gap)).sum()
            le(-(p*np.log(p)).sum()-(joint*info).sum(), loss)
            n_c = 20
            penalty = n_c*np.log(np.sum(pi[:, None]*C*A**(-1/n_c)))
            G, H = L-penalty, L+2*math.log(R)
            le(loss, 10+3*(n_c+2)+(H-G)*(2*risk+2*ell(2*risk)))
            for s in (.5, 1., 4., 8., 12.):
                e = np.exp(-s)
                local_bad = ((gap > s)*(F0[:, None, :]**2)*post[:, :, None]).sum(axis=(0, 2))
                running = np.cumsum(w[:, ::-1], axis=1)[:, ::-1]
                coef = 2*(e+V)
                bound = (w*np.minimum(1., coef[:, None]/np.maximum(1e-300, running))).sum(axis=1)
                le(local_bad, 2*V+2*bound)
                le(bound, np.array([ell(t) for t in coef]))
                for j in range(n):
                    low = info < energy[j]-s
                    mask = energy >= energy[j]
                    le((post*low).sum(axis=0)*w[:, mask].sum(axis=1), coef)
                    le((post*low).T@((F0[:, mask]**2).sum(axis=1)), e+V)
                expected = (root_law*(gap > s)).sum()
                eq(expected, weights@local_bad)
                cap = 2*risk+2*ell(2*e+2*risk)
                le(expected, cap)
                nonvacuous += int(cap < 1)
                le(p@(energy > H+2*s), np.exp(-s))
                le(joint[info < G-3*s].sum(), np.exp(-s/n_c)+2*np.exp(-s))
                costs += 1
            populations += 1
    assert nonvacuous > 30
    print(f'Energy      {populations} posterior reconstructions, {costs} coupled tails,'
          f' {nonvacuous} nonvacuous bounds')


def prices():
    checked = 0
    for z, g, cr in product((F(1, 100), F(1, 10), F(1, 4)), (F(2), F(5)), (F(1), F(10))):
        v = min(F(1, 4), z/(200*cr))
        for N in (math.ceil(2/v), 1000039, 8000000):
            b = int(v*N)
            a = v**2/2048
            assert a*N**2 <= F(b**2, 512)
            assert F(41, 1024)+F(2, 32) < F(1, 8)
            assert F(125, 1024) < F(1, 6)
            assert 2*F(1, 2**36) <= F(1, 8192**2*512)
            assert (F(25, 2)*4*v*cr+21*z/100) <= 23*z/50 < z/2
            for rho in (g/8, g/3):
                assert rho+4*z < g
                assert g-rho-3*z >= z
                checked += 1
    for alpha, ell, size in product((F(1, 3), F(1, 11), F(1), F(3, 2)),
                                   (F(1), F(2), F(5)), (F(5), F(40))):
        L = size*ell
        warm = L/(1+alpha)-F(1, 7)
        H = ((1+alpha)*L-warm)/alpha
        assert H >= (2+alpha)*L/(1+alpha)
        d = alpha/(1+alpha)
        assert F(41, 200)*d+d/4 == F(91, 200)*d
        assert 2*L-H == alpha*L/(1+alpha)-F(1, 7)/alpha
        checked += 1
    print(f'Budgets     {checked} rational clocks, losses and pressure slopes')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    docs()
    tables = [circle(*params) for params in (
        ([1, 2], .67, 8), ([3, 2], .91, 8), ([1, 2, 3], .71, 4),
        ([2, 4, 3], .87, 4), ([1, 3, 4, 2], .91, 4), ([2, 3, 3, 1], .77, 4))]
    scalar_checks(tables)
    individual_trials()
    minimizers(tables)
    true_codes()
    exact_positives()
    projected_tables()
    scalar_interpolation()
    two_sided(tables)
    torus_control()
    maxwell()
    prices()
    recursive_reports(tables)
    posterior_tables()
    marked_branches(tables)
    dictionary_fan(tables)
    thermal_limits()
    energy_coupling(tables)
    if args.lean:
        lean()


if __name__ == '__main__':
    main()


"""DPE. Deterministic local checks, no generated data files or Wilson simulation."""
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
import numpy as np

HERE = Path(__file__).resolve().parent


def docs():
    source = (HERE / 'README.md').read_text()
    tags = re.findall(r'\\tag\{DPE(\w+)\}', source)
    assert tags == list(map(str, range(1, 97))), tags
    for left, right in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert source.count(left) == source.count(right)
        for block in re.findall(re.escape(left)+'(.*?)'+re.escape(right), source, re.S):
            assert block.count('{') == block.count('}'), block
            assert block.count(r'\begin{') == block.count(r'\end{'), block
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', source, re.M)
    refs = re.findall(r'\]\(([^ #)]+)\)', source)
    for ref in refs:
        assert not ref.startswith('/') and (HERE / ref).is_file(), ref
    assert source.count('~~~') % 2 == 0
    print('Text        %d DPE formulas and %d local links' % (len(tags), len(refs)))


def lean():
    root = HERE.parents[3] / 'VerifiedCore'
    version = (root / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((root / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    source = (HERE / 'Audit.lean').read_text()
    assert not re.search(r'\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b', source)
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
    records = re.findall(r"'Persistence200\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    records.extend((n, '') for n in re.findall(
        r"'Persistence200\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(n for n, _ in records) == sorted(names)
    for name, axes in records:
        assert not axes or set(axes.split(', ')) <= {
            'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean        %d declarations, v4.32.0, one thread, standard axioms' % len(names))


def eq(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def le(x, y, tol=2e-10):
    assert np.all(np.asarray(x) <= np.asarray(y)+tol), (x, y)


def exact():
    # Rational nonconstant Perron vector. Compute closed paths from all arcs.
    rows = 0
    for seed, rate in (([1, 2], F(3, 4)), ([2, 1, 3], F(4, 5)),
                       ([2, 1, 3, 1], F(1, 3))):
        m = len(seed)
        u = np.array(seed, object)
        S = rate*np.eye(m, dtype=object)+(1-rate)*np.outer(u, u)/(u@u)
        N = 8
        M = [np.eye(m, dtype=object)]
        for _ in range(N*2):
            M.append(M[-1]@S)
        K = np.trace(M[N])
        R = np.trace(M[N//2])/K
        dN = np.diag(M[N])
        pi = dN/K
        assert K == 1+(m-1)*rate**N and sum(pi) == 1
        assert 1/R**2 <= np.trace(M[2*N])/K <= 1
        for b in (1, 2, 3):
            G = N//2-b
            d = np.diag(M[2*G])
            for j in range(-b, b+1):
                W = K*M[N//2-j]*M[N//2+j]/np.outer(dN, dN)
                assert np.array_equal(W@pi, np.ones(m, dtype=object))
                actual = np.zeros_like(W)
                for i, x, k in product(range(m), repeat=3):
                    q = M[b+j][i, x]*M[b-j][x, k]*M[2*G][i, k]/K
                    if q == 0:
                        continue
                    t = F(0)
                    for y in range(m):
                        h = K*M[G][i, y]*M[G][k, y]/(M[2*G][i, k]*dN[y])
                        t += h*pi[y]
                        p = M[b+j][i, x]*M[b-j][x, k]*M[G][k, y]*M[G][i, y]/K
                        assert p == q*pi[y]*h
                        actual[x, y] += p
                        B2 = d[i]*d[k]/M[2*G][i, k]**2
                        assert B2 >= 1
                        z2m = K**2*M[G][i, y]**2/(d[i]*dN[y])
                        z2p = K**2*M[G][k, y]**2/(d[k]*dN[y])
                        assert B2*z2m*z2p == K**2*h**2
                        rows += 1
                    assert t == 1
                assert np.array_equal(actual, W*np.outer(pi, pi))
    print('Rational    %d exact conditional rows with both strip ends' % rows)


def circuit(seed, rate, N):
    # Positive kernels with a simple Perron root. The private midpoint
    # used below is an explicit factor R R*, only for these finite arrays.
    u = np.array(seed, float)
    u /= np.linalg.norm(u)
    P = np.outer(u, u)
    Q = np.eye(len(seed))-P

    def kernel(t):
        return P+rate**t*Q

    S = kernel(1)
    states = np.array(list(product(range(len(seed)), repeat=N)), dtype=int)
    mu = np.prod(S[states, np.roll(states, -1, axis=1)], axis=1)
    K = np.trace(kernel(N))
    eq(mu.sum(), K)
    mu /= K
    pi = np.diag(kernel(N))/K
    eq(np.bincount(states[:, 0], mu), pi)
    return states, mu, pi, kernel


def finite_heat(states, mu, S):
    # Actual reversible whole-circle dynamics on the enumerated binary table.
    # This jump process is only used to check conditional and spectral identities.
    n, N = states.shape
    H = np.zeros((n, n))
    for i, x in enumerate(states):
        for j in range(N):
            flip = i ^ (1 << (N-1-j))
            vals = S[x[j-1], :]*S[:, x[(j+1) % N]]
            H[i, flip] = vals[1-x[j]]/vals.sum()
            H[i, i] -= H[i, flip]
    D = np.sqrt(mu)
    G = -H*D[:, None]/D[None, :]
    eq(G, G.T)
    lam, U = np.linalg.eigh(G)
    eq(lam[0], 0)
    assert lam[1] > 0
    lam[0] = 0.

    cache = {}

    def T(s):
        if s not in cache:
            # Uniformisation avoids subtracting ill-conditioned eigenvectors
            # in entries connecting very unlikely states.
            R = np.eye(n)+H/N
            assert R.min() >= 0
            term = np.eye(n)*math.exp(-N*s)
            P = term.copy()
            for k in range(1, 100):
                term = (term@R)*(N*s/k)
                P += term
                if k > 10 and term.max() < 1.e-18:
                    break
            eq(P.sum(1), 1)
            eq(mu@P, mu)
            eq(mu[:, None]*P,
               D[:, None]*((U*np.exp(-lam*s))@U.T)*D[None, :])
            cache[s] = P
        return cache[s]

    return lam, U, T


def affinity(w, v, pi):
    return (np.sqrt(w)*pi)@np.sqrt(v).T


def static(states, mu, pi, Kt, b, j):
    # Construct the actual whole field first. Its retained opposite slice
    # and the auxiliary integration variable are distinct.
    N = states.shape[1]
    n = len(pi)
    K = np.trace(Kt(N))
    g = N//2-b
    d = np.sqrt(np.diag(Kt(2*g)))
    dN = np.sqrt(K*pi)
    minus, plus = states[:, -b], states[:, b]
    B = d[minus]*d[plus]/Kt(2*g)[minus, plus]
    Q = mu[:, None]*pi
    rho = B[:, None]*Q
    a = rho.sum()
    r = np.trace(Kt(2*g))/K
    eq(a, d@Kt(2*b)@d/K)
    le(1, B)
    le(a, r)
    Z = [K*Kt(g)[end]/(d[end, None]*dN) for end in (minus, plus)]
    h = B[:, None]*Z[0]*Z[1]/K
    p = Q*h
    eq(h@pi, 1)
    eq(p.sum(0), pi)
    eq(p.sum(1), mu)
    eq(np.sum(p*B[:, None]), a)
    eq(np.sum(rho*Z[0]**2), K*a)
    eq(np.sum(rho*Z[1]**2), K*a)
    for end in (minus, plus):
        eq(np.bincount(end, mu), pi)
    R = Kt(.5)
    eq(R@R.T, Kt(1))
    cond = (R[:, None, :]*R[None, :, :])/Kt(1)[:, :, None]
    eq(cond.sum(-1), 1)

    def means(x, sign, remaining):
        return K*Kt(g+remaining)[x]/((Kt(remaining)@d)[x, None]*dN)

    def wk(k):
        return K*Kt(N//2-k)*Kt(N//2+k)/np.outer(K*pi, K*pi)

    # All positions, including the ends and the asymmetric case.
    w0 = wk(0)
    A = Kt(N)/np.outer(dN, dN)
    eq(A, affinity(w0, w0, pi))
    for k in range(-b, b+1):
        x = states[:, k]
        w = wk(k)
        eq(w@pi, 1)
        recorded = np.eye(n)[x].T@p
        true = np.eye(n)[x].T@(mu[:, None]*np.eye(n)[states[:, N//2]])
        eq(recorded, true)
        eq(true, w*np.outer(pi, pi))
        m = [means(x, sign, b-sign*k) for sign in (-1, 1)]
        le(m[0]*m[1], K*w[x])
        eq(np.sum(rho*m[0]*m[1]), K)
        le(np.sum(p*(h/w[x])**.2), a)
        for l in (0, 1):
            le(np.sum(p*np.sqrt(Z[l]/m[l])), a)
            if k == 0:
                eq(np.sum(p*Z[l]/m[l]), a)
        ell = affinity(w, w0, pi)
        le(pi@ell@pi, 1/K)
        le(affinity(w, w, pi), A)
    # Logarithmic means at the private midpoints, with exact conditional
    # expectation over the inserted variable, in both directions.
    tmp = []
    for l, sign in enumerate((-1, 1)):
        length = b+sign*j
        x = states[:, -j]
        base = means(x, sign, length)
        logF = np.zeros_like(p)
        assert length >= 1
        for k in range(length):
            y = states[:, -j+(k+1)*sign]
            z = means(np.arange(n), sign, length-k-.5)
            gamma = cond[x, y]
            # One exact conditional martingale step under the unnormalised arm.
            D1 = Kt(length-k)@d
            Dm = Kt(length-k-.5)@d
            step = R*Dm[None, :]/D1[:, None]
            eq(step.sum(1), 1)
            eq(step@z, means(np.arange(n), sign, length-k))
            eq(np.sum(p*base*(gamma@(1/z))), 1)
            def q(t):
                return 1-3*t*t+2*t**3
            weight = q(k/length)-q((k+1)/length)
            logF += weight*(gamma@np.log(z))
            x = y
        F0 = np.exp(logF)
        le(np.sum(p*base/F0), 1)
        for xval in range(n):
            group = states[:, -j] == xval
            le(np.sum(rho[group]*F0[group], 0), np.sum(rho[group]*base[group], 0))
            le(np.sum(rho[group]*F0[group]**2, 0), np.sum(rho[group]*Z[l][group]**2, 0))
        tmp.append(F0)
    G = tmp[0]*tmp[1]/K
    le(np.sum(Q*G), 1.)
    endw = wk(-j)[states[:, -j]]
    le(np.sum(Q*G**1.5/np.sqrt(endw)), a)
    if j == 0:
        le(np.sum(p*(h/G)**.2), a**.6)
    else:
        le(np.sum(p*(h/G)**(1/7)), a**(5/7))
    return h, G, a, r, A, wk


def events(P, pi, A, K, R, B, T, U, lam, mu, states, Kt):
    N = states.shape[1]
    n = len(pi)
    D = P/np.outer(pi, pi)
    eq(P, P.T)
    eq(P.sum(axis=1), pi)
    A2 = np.sum(np.outer(pi, pi)*A*A)
    eq(A2, np.trace(Kt(2*N))/K**2)
    le(1/(K*R**2), A2)
    le(A2, 1/K)
    z, v = np.linalg.eigh(Kt(1))
    W = -N*np.log(z)
    p = z**N/K
    f = v/np.sqrt(pi[:, None])
    F0 = f*np.sqrt(p)
    eq(F0@F0.T, A)
    eq(f.T@(pi[:, None]*f), np.eye(n))
    eq(np.sum(P*np.log(D)) >= np.log(K)+np.sum(P*np.log(A))-1e-12, True)
    # Independently form compressed physical and auxiliary spectral matrices.
    rows = np.eye(n)[states[:, 0]]
    count = 0
    for bits in range(1, 2**n):
        mask = ((bits >> np.arange(n)) & 1).astype(bool)
        E = mask[:, None]*mask
        J = np.sqrt(mu[:, None])*(rows@(f*mask[:, None]))
        C = J.T@U
        q = np.sum(P*E)
        le(pi[mask].sum()**2, q)
        direct = np.sum(P*A*E)
        eq(direct, np.sum((p[:, None]*np.exp(-T*lam))*C**2))
        for cutoff, L in product((.1, 1., 2., 12.), (.2, 3., 30., 600.)):
            block = C[W <= cutoff][:, N*N*lam <= L]
            sv = np.linalg.svd(block, compute_uv=False)**2
            le(sv, 1.)
            le(direct-R*math.exp(-cutoff/2)-math.exp(-T*L/(N*N)), np.sum(sv)/K)
            le((W <= cutoff).sum(), K+(1+math.exp(cutoff/2))*K*(R-1))
            trim = F0[:, W <= cutoff]
            le(np.sum(P*np.abs(A-trim@trim.T)), R*math.exp(-cutoff/2))
            for zeta in (.05, .38, .99):
                lhs = (sv >= zeta).sum()/K
                le(np.sum(sv)/K-zeta*R*math.exp(cutoff/2), lhs)
                count += 1
    # Eliminate all one-sided scale factors in the four-partition test.
    W = Kt(N)
    ratios = []
    for a0 in (W, A, W*(np.arange(n)[:, None]+1)*(np.arange(n)[None, :]+3)):
        prod0 = a0[:, :, None, None]*a0[None, None, :, :]
        ratios.append(prod0/prod0.transpose(0, 3, 2, 1))
    eq(ratios[0], ratios[1])
    eq(ratios[1], ratios[2])
    return count


def paths():
    checked = trials = changed = mismatch = 0
    for rate, seed in ((.3, [1, 2]), (.7, [2, 3]), (.92, [2, 1]), (.985, [3, 4])):
        states, mu, pi, Kt = circuit(seed, rate, 8)
        lam, U, heat = finite_heat(states, mu, Kt(1))
        n = len(pi)
        K, R = np.trace(Kt(8)), np.trace(Kt(4))/np.trace(Kt(8))
        for b, j in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)):
            h, G, a, r, A, wk = static(states, mu, pi, Kt, b, j)
            s = .00005
            H = heat(s)
            eq(H, heat(s/2)@heat(s/2))
            # Private exterior resampling and true lag give different laws.
            Y = np.eye(n)[states[:, 4]]
            V = np.eye(n)[states[:, -j]]
            actual = Y.T@(mu[:, None]*H)@V
            private = (h*pi).T@(mu[:, None]*H)@V
            changed += int(np.max(np.abs(actual-private)) > 1e-14)
            for d in (1, 2, 7):
                alpha = 1/d
                M0 = np.sum(mu[:, None]*pi * G**(1+alpha) * (H@G**(-alpha)))
                le(M0, 1)
                for k in ([j] if j else range(-b, b+1)):
                    X = np.eye(n)[states[:, k]]
                    P = X.T@(mu[:, None]*H)@V
                    eq(P, (heat(s/2)@X).T@(mu[:, None]*(heat(s/2)@V)))
                    true = wk(k)[states[:, k]]
                    end = wk(-j)[states[:, -j]]
                    n1 = 12*d+14 if j else 9*d+11
                    sig = (15*d+22)/2 if j else (9*d+16)/2
                    beta = 1/n1
                    Ak = affinity(wk(k), wk(-j), pi)
                    # First integrate out the auxiliary value at fixed full path.
                    # Then integrate each separate heat channel once by matrix product.
                    left = np.sum(P*Ak**(-beta))
                    rhs = np.sum((mu[:, None]*pi)*h**(1+beta)*
                                 true**(-beta/2)*(H@end**(-beta/2)))
                    le(left, rhs)
                    le(rhs, a**(sig/n1))
                    le(a**(sig/n1), r**(sig/n1))
                    if j:
                        le(np.sum(P*A**(-beta)), left)
                    if k == 0 and j == 0 and d == 1:
                        checked += events(P, pi, A, K, R, b, s, U, lam, mu, states, Kt)
                    trials += 1
            # An observable moved by a non-tiny whole-state time sees the difference.
            H = heat(.9)
            actual = Y.T@(mu[:, None]*H)@V
            private = (h*pi).T@(mu[:, None]*H)@V
            mismatch += int(np.max(np.abs(actual-private)) > 1e-9)
    # Nonbinary arrays check midpoints and highly asymmetric cuts separately.
    for rate, seed in ((.62, [1, 2, 4]), (.92, [4, 1, 2])):
        states, mu, pi, Kt = circuit(seed, rate, 8)
        for b, j in ((2, 0), (3, 2)):
            static(states, mu, pi, Kt, b, j)
    assert changed > 0 and mismatch == 24, (changed, mismatch)
    print('Whole path  %d fused laws, %d compressed spectra, %d distinct true/private pairs' %
          (trials, checked, mismatch))


def columns():
    # Re-use no fitted constants. Measure each defect directly on the whole table,
    # then compare it to the individual terms in DPE68--77.
    counts = ranks = 0
    for r, seed in ((.28, [1, 3]), (.71, [2, 3]), (.925, [3, 2]), (.994, [5, 6])):
        states, mu, pi, Kt = circuit(seed, r, 8)
        lam, U, heat = finite_heat(states, mu, Kt(1))
        n, N = states.shape
        K = np.trace(Kt(N))
        X = K*K/np.trace(Kt(2*N))
        ell = np.log(X)
        cap = ell**(4/3)
        f = np.eye(2)[states[:, 0]]
        g = np.eye(2)[states[:, N//2]]
        joint = f.T@(mu[:, None]*g)
        eq(joint, Kt(N//2)**2/K)
        H = np.sqrt(joint/pi[:, None])
        A = H@H.T
        eq(A, Kt(N)/(K*np.sqrt(np.outer(pi, pi))))
        z, v = np.linalg.eigh(Kt(1))
        W = -N*np.log(z)
        p = z**N/K
        phi = v/np.sqrt(pi[:, None])
        J = np.sqrt(mu[:, None])*phi[states[:, 0]]
        Jbar = np.sqrt(mu[:, None])*phi[states].mean(axis=1)
        col = H[states[:, 0]]
        eq(col, (phi*np.sqrt(p)@v.T)[states[:, 0]])
        mean = H[states].mean(axis=1)
        drift = (p*np.sum((J-Jbar)**2, axis=0)).sum()
        eq(drift, np.sum(mu[:, None]*(col-mean)**2))
        ds = ((states[:, 0]+states[:, N//4]) == 2).astype(int)
        labels = np.eye(2)[ds]
        # Conditional product with a symmetric pair label. Its one-slice
        # replacement is the state itself, and has no discrepancy as a decoder.
        tab = labels.T@(mu[:, None]*f)
        mix = tab.T@(tab/tab.sum(axis=1, keepdims=True))
        tv = lambda p0, p1: .5*np.abs(p0-p1).sum()
        leak = np.sum(mu*(states[:, 0] != ds))
        le(tv(mix, np.diag(pi)), 5*leak)
        dist = np.sum(mu[:, None]*(col-f)**2)
        le(dist, 2*(tv(mix, joint)+5*leak))
        defect = np.sum(mu[:, None]*(col-labels)**2)
        le(defect, 2*dist+4*leak)
        B = lam*X*ell*N*N
        weight = np.minimum(B, cap)
        coeff = U.T@J
        costs = (coeff**2)@p
        eq(costs.sum(), 1)
        cls = U.T@(np.sqrt(mu[:, None])*labels)
        cut = np.sum(weight[:, None]*cls**2)
        le(weight@costs, 2*cut+2*cap*defect)
        # Project onto the joint subspace. Time averaging is on the lifted
        # functions in state coordinates. It commutes with the true heat matrix.
        Q = np.zeros((n, n))
        for k in range(N):
            shifts = np.roll(states, -k, axis=1)@(2**np.arange(N-1, -1, -1))
            Q[np.arange(n), shifts] += 1/N
        eq(Q@Q, Q)
        eq(Q, Q.T)
        eq(Q@J, Jbar)
        Y = (U*lam)@U.T
        eq(Q@Y, Y@Q)
        for d in (.1*cap, .5*cap, cap):
            block = U[:, B <= d].T@Jbar
            sv = np.linalg.svd(block, compute_uv=False)**2
            residual = 2-sv.sum()
            le(residual*d*p.min(), weight@costs+cap*drift)
            for eta in (.05, .25, .75):
                le(2-residual/eta, (sv >= 1-eta).sum())
                ranks += 1
        for t in (.011, .35, .85):
            lag = heat(t)
            stat = mu[:, None]*lag
            self_a = np.sum((f.T@stat@f)*A)
            eq(self_a, costs@np.exp(-t*lam))
            good = B <= cap
            mass = costs[good].sum()
            le(mass*np.exp(-t*(weight@costs)/(mass*X*ell*N*N)), self_a)
            for k in range(N):
                other = np.eye(2)[states[:, k]]
                law = f.T@stat@other
                a = np.sum(law*A)
                diff = H[states[:, k]]-col
                eq(self_a-a, .5*np.sum(diff*(stat@diff)))
                le(a, self_a)
                le(self_a-a, .5*np.sum(mu[:, None]*diff**2))
                info = np.log(law/np.outer(pi, pi))
                le(a*np.log(K)-np.log(2), np.sum(law*info))
                for w in (.01, .1, .3, .6):
                    le(a-math.exp(-w), law[info >= np.log(K)-w].sum())
                for m in (2, 3, 5, 7):
                    rivals = np.array(list(product(range(2), repeat=m-1)))
                    worst = A[rivals].max(axis=1)
                    score = np.maximum(A[None]-2*worst[:, None], 0)
                    avg = np.einsum('ab,r,rab->', law, pi[rivals].prod(axis=1), score)
                    le(a-2*(m-1)/K, avg)
                    # With both states kept as separate cells, only a lone
                    # representative of its state can win a positive score.
                    le(avg, 2/m)
                    counts += 1
    print('Columns     %d whole-table batch scores and %d projected ranks' % (counts, ranks))


def record_shell():
    samples = 0
    for m, a in product((16, 32, 64, 128), (.18, .7, 1.15)):
        eye = np.eye(m)
        P = np.ones_like(eye)/m
        root = math.exp(-a)
        # Use independent matrix multiplications for half and full circles.
        h = P+math.exp(-a/2)*(eye-P)
        h2 = h@h
        K = np.trace(h2)
        K2 = np.trace(h2@h2)
        X = K*K/K2
        ell = np.log(X)
        cx = np.log(K/K2)
        F0 = np.sqrt(m/K)*h
        A = F0@F0.T
        eq(np.diag(A), 1)
        eq(A.mean(), 1/K)
        eq(((F0-eye)**2).sum(axis=1),
           2-2*(1+(m-1)*math.sqrt(root))/math.sqrt(m*K))
        w = -np.log(np.linalg.eigvalsh(h2))
        if m >= 64:
            assert (np.abs(w[:-1]-cx) <= X**(-1/3)).all()
        leakage = (1-root)/K
        eq(A[0, 1], leakage)
        for v in (.02, .5, 1., 3., 8.):
            lag = math.exp(-v)*eye+(1-math.exp(-v))*P
            aa = np.sum(lag*A)/m
            eq(aa, math.exp(-v)+(1-math.exp(-v))/K)
            information = np.sum(lag*np.log(m*lag))/m
            le(aa*np.log(K)-np.log(2), information)
            fast = math.exp(-v*X*ell)*eye+(1-math.exp(-v*X*ell))*P
            le(np.sum(fast*A)/m, aa)
            for count in (2, 3, m//2, 2*m):
                prob = (1-1/m)**(count-1)
                # Compute the maximum rival through its distribution function.
                score = np.sum(lag*np.maximum(A-2*leakage, 0))*prob/m
                eq(score, prob*lag[0, 0]*max(0, 1-2*leakage))
                le(aa-2*(count-1)/K, score)
                le(score, m/count)
                samples += 1
    print('Shell       %d positive-shell refresh and ranking tests' % samples)


def binary_reports():
    # Exactly integrate a two-dimensional isotropic direction over all sectors.
    # Compute the maximum of the M-1 alternatives by its discrete CDF. All
    # alternatives use the very same hyperplanes as the true row.
    a = np.array([[.3, 2., 8.], [4., 2., 1.], [12., 1., 3.]])
    a /= np.linalg.norm(a, axis=1, keepdims=True)
    pi = np.array([.21, .37, .42])
    A = a@a.T
    v = np.column_stack((a[:, 0], np.linalg.norm(a[:, 1:], axis=1)))
    bar = v@v.T
    le(A, bar)
    le(bar-A, 2*np.outer(v[:, 1], v[:, 1]))
    score = (2/math.pi)*np.arcsin(np.clip(bar, 0, 1))
    np.fill_diagonal(score, 1.)
    le(bar/2, score)
    le(score, bar)
    cut = np.unique(np.r_[0., np.arctan2(v[:, 1], v[:, 0])+math.pi/2, math.pi])
    weights = np.diff(cut)/math.pi
    theta = (cut[1:]+cut[:-1])/2
    bs = np.sign(v@np.array([np.cos(theta), np.sin(theta)]))
    eq((bs*weights)@bs.T, score)
    laws = np.stack([t*np.diag(pi)+(1-t)*np.outer(pi, pi) for t in (0., .45, .98)])
    counts = np.array([2, 3, 6, 23, 139, 5000])

    def maximum_score(mat, factor):
        value = np.zeros((len(laws), len(counts)))
        for y in range(len(pi)):
            vs = np.maximum(0., mat[:, y])
            old = np.zeros(len(counts))
            for x in np.unique(vs):
                prob = (pi[vs <= x].sum())**(counts-1)
                gains = np.maximum(0., mat[:, y]-factor*x)
                value += np.outer(laws[:, :, y]@gains, prob-old)
                old = prob
            eq(old, 1.)
        return value
    ideal = maximum_score(score, 2.)
    continuous = maximum_score(A, 1.)
    e_true = (laws*A).sum((1, 2))
    err_true = (laws*(bar-A)).sum((1, 2))
    le(ideal, continuous+err_true[:, None])
    le(e_true[:, None]/2-2*(counts-1)*(pi@bar@pi), ideal)
    # Directly sum multinomial weights for each shared set of d directions.
    tested = 0
    for d in (1, 2, 4, 7, 12, 17):
        probs = 0.
        mean = np.zeros_like(bar)
        expected = np.zeros_like(ideal)
        deviation = 0.
        tails = 0.
        for mult in product(range(d+1), repeat=len(weights)-1):
            last = d-sum(mult)
            if last < 0:
                continue
            occ = np.array((*mult, last))
            mass = math.factorial(d)*np.prod(weights**occ)
            mass /= math.prod(math.factorial(int(k)) for k in occ)
            probs += mass
            bits = np.repeat(bs, occ, axis=1)
            mat = bits@bits.T/d
            mean += mass*mat
            assert np.linalg.matrix_rank(mat, tol=1.e-9) <= d
            raw = maximum_score(mat, 2.)
            price = len(np.unique(bits, axis=0))/counts
            le(raw, price)
            le(price, 2**d/counts)
            expected += mass*raw
            deviation += mass*np.max(np.abs(mat-score))
            tails += mass*(np.abs(mat-score) >= .55)
            tested += 1
        eq(probs, 1.)
        eq(mean, score)
        le(deviation, math.sqrt(2*math.log(2*bar.size)/d))
        le(tails, 2*math.exp(-d*.55**2/2))
        le(ideal-3*np.sqrt(2*np.log(2*counts)/d), expected)
        le(expected, continuous+err_true[:, None]+3/math.sqrt(d))
    # Gauge the exponent choices at widely differing thermal costs.
    for zeta, gamma, cr in product((F(1, 81), F(7, 3)), (F(1, 100), F(3)),
                                    (F(1, 2), F(512))):
        alpha = min(zeta/4, gamma/3)
        width = min(F(1, 4), alpha/(101*cr))
        assert 3*alpha < zeta and 2*alpha < gamma
        assert 50*width*cr < alpha/2
        assert width**2/2048 == (width/2)**2/512
        assert (alpha-alpha/2)/20 == alpha/40
    print('Bits        %d angular multinomials, ranks, ties and shared rival scores' % tested)


def weighted_bridge():
    # Direct time and space finite differences for two different backward
    # Gaussian mixtures, then a separate integration of the exact lognormal
    # stochastic exponential with a nonconstant deterministic volatility.
    rng = np.random.default_rng(200017)
    def schedule(t):
        return 1-3*t*t+2*t**3

    def weight(t):
        return 6*t*(1-t)

    tested = 0
    for _ in range(50):
        y = rng.uniform(-2., 2., 6)
        a = rng.uniform(.2, 1., 6)
        b = rng.uniform(.1, 1., 6)
        beta = rng.uniform(.4, 1.7)

        def components(t, z):
            den = np.exp(-beta*(z-y)**2/(2*(1-t)))/np.sqrt(1-t)
            dx = -beta*(z-y)/(1-t)
            x, w = den@a, den@b
            return x, w, (den*dx)@b/w-(den*dx)@a/x

        def field(t, z):
            x, w, _ = components(t, z)
            return x*(w/x)**schedule(t)

        z = rng.uniform(-.7, .7)
        for t in (.17, .38, .69, .78):
            h = .0006
            x, w, dl = components(t, z)
            second = (-field(t, z+2*h)+16*field(t, z+h)-30*field(t, z)
                      +16*field(t, z-h)-field(t, z-2*h))/(12*h*h)
            dt = (-field(t+2*h, z)+8*field(t+h, z)-8*field(t-h, z)
                  +field(t-2*h, z))/(12*h)
            c = schedule(t)
            target = field(t, z)*(-weight(t)*math.log(w/x)-c*(1-c)*dl**2/(2*beta))
            eq(dt+second/(2*beta), target, 1.2e-7)
            tested += 1

    nodes, weights = np.polynomial.legendre.leggauss(16)
    t, weights = (1+nodes)*.5, weights*.5
    eq(weights@weight(t), 1.)
    le(weight(t)**2, 12*schedule(t)*(1-schedule(t)))
    for _ in range(60):
        # For Psi=Int w log Z, evaluate its mean and variance directly on
        # the triangle via Cov(log Z_t,log Z_s)=V(min(t,s)).
        poly = np.polynomial.Polynomial(rng.normal(0., .4, 5))
        variance = (poly*poly).integ()
        expected = -.5*(weights@(weight(t)*variance(t)))
        uv = t[:, None]*t[None, :]
        triangle = weights@(weight(t)*t*((weight(uv)*variance(uv))@weights))
        via_q = weights@(schedule(t)**2*poly(t)**2)
        eq(2*triangle, via_q)
        energy = weights@(schedule(t)*(1-schedule(t))*poly(t)**2)/2
        eq(math.exp(expected+triangle+energy), 1.)
        le(weights@(weight(t)**2*poly(t)**2)/24, energy)
    print('Bridges     %d backward heat identities and 60 double-integral costs' % tested)


def harmonic_clock():
    # Compare integrated reciprocal cost calculated from quadrature and an
    # independent primitive. Test weighted Gaussian-bridge martingales by
    # integrating the full minimum-time covariance on the two triangles.
    left = 1/512
    g, w = np.polynomial.legendre.leggauss(28)

    def integrate(a, b):
        return a+(b-a)*(1+g)/2, (b-a)*w/2

    def rate(t):
        return 2*((1-t)**2+t*t)+12*np.minimum(t, 1-t)**2

    def primitive(t):
        return np.arctan((8*t-1)/np.sqrt(7))/(2*np.sqrt(7))

    total = 2*(primitive(.5)-primitive(left))
    nodes, weights = integrate(left, .5)
    eq(total, 2*(weights@(1/rate(nodes))))
    low = F(3, 11)+F(3, 17)-F(1, 256)
    assert low > F(4, 9) and F(2, 45)*F(22, 7)**2 < F(4, 9)
    assert total > float(low)
    n0, w0 = integrate(0, 1)
    eq(w0@(n0**4*(1-n0)**4/(1+n0**2)), 22/7-math.pi)
    for i, a in enumerate((0., .25)):
        z, q = integrate(a, a+.25)
        eq(4*(q@rate(z)), (11+6*i)/6)
    rng = np.random.default_rng(200094)
    checked = 0
    for b in (1, 2, 5, 11):
        points = np.column_stack((nodes, 1-nodes)).T.ravel()
        us = np.tile(points, b)
        weights0 = np.tile(weights, 2*b)
        step = np.repeat(np.arange(b), len(points))
        def factors(t):
            mask = t >= .5
            delta = (primitive(np.minimum(t, 1-t))-primitive(left))/total
            local = np.where(mask, 1-delta, delta)
            v = ((step[:, None] if t.ndim == 2 else step)+local)/b
            q = np.cos(math.pi*v/2)**2
            dv = 1/(b*total*rate(t))
            dens = .5*math.pi*np.sin(math.pi*v)*dv
            return q, dens
        q, dens = factors(us)
        eq(weights0@dens, 1.)
        eq((dens*b*total*rate(us))**2, math.pi**2*q*(1-q))
        for _ in range(12):
            f = np.polynomial.Polynomial(rng.normal(size=5))
            V = (f*f).integ()
            # Split the upper triangle at the midpoint, and complete whole
            # subsequent steps by integrating the derivative of q exactly.
            last = np.where(us <= .5, .5, 1-left)
            v, wi = integrate(us[:, None], last[:, None])
            right = np.where(us <= .5, .5, 1.)
            cumulative = ((wi*factors(v)[1]).sum(axis=1)
                          +np.cos(math.pi*(step+right)/(2*b))**2)
            eq(cumulative, q)
            variance = step*(V(1-left)-V(left))+V(us)-V(left)
            mean = -.5*weights0@(dens*variance)
            triangular = weights0@(dens*variance*cumulative)
            energy = .5*weights0@(q*(1-q)*f(us)**2)
            eq(mean+triangular+energy, 0.)
            # Worst cost from fixed-u contraction, including the two
            # incident steps. The rate is identical across all b steps.
            out = np.sqrt((rate(us)*(dens*f(us))**2).reshape(b, -1).sum(axis=0))
            grad2 = (np.tile(weights, 2)@out)**2
            le((b*b/45)*grad2, energy)
            checked += 1
    approx = sum(F(2, (2*i+1)*2**(2*i+1)) for i in range(4))
    assert approx == F(7379, 6720)
    assert F(4, 45)*(2*approx-2) >= F(1, 58)
    assert 58*760**2 < 2**25
    for n in range(57000, 137001, 8):
        assert n <= 760*(n//750)
    assert F(17*4*10, 750) == F(68, 75)
    assert (F(143, 150)-F(68, 75))/29 == F(7, 4350)
    assert F(68, 75)+F(1, 30) == F(47, 50)
    print('Clock       %d harmonic schedules with full covariance and drift' % checked)


def quaternion():
    # Unit-quaternion multiplication, cubic spatial lattice with two temporal
    # slices. Use actual group products at each source and target.
    rng = np.random.default_rng(200019)

    def norm(a):
        return a/np.linalg.norm(a, axis=-1, keepdims=True)

    def times(a, b):
        s, x = a[..., :1], a[..., 1:]
        t, y = b[..., :1], b[..., 1:]
        return np.concatenate((s*t-np.sum(x*y, axis=-1, keepdims=True),
                               s*y+t*x+np.cross(x, y)), axis=-1)

    def inv(a):
        return a*np.array([1., -1., -1., -1.])

    def tangent(a, small):
        v = norm(np.concatenate((np.ones(a.shape[:-1]+(1,)), small), -1))
        return times(v, a)

    def gauge(a, g):
        return times(times(g[src], a), inv(g[dst]))

    L = 3
    V = L**3
    labels = np.arange(V).reshape((L,)*3)
    src = np.repeat(np.arange(V), 3)
    dst = np.stack([np.roll(labels, -1, axis=i).ravel()
                    for i in range(3)], axis=1).ravel()
    assert np.all(np.bincount(src)+np.bincount(dst) == 6)
    count = 0
    for _ in range(6):
        A, C = norm(rng.normal(size=(2, 3*V, 4)))
        links = norm(rng.normal(size=(V, 4)))
        B = gauge(C, links)
        c = rng.normal(size=(3*V, 1))
        # The probe is gauge invariant but nonlinear in every interpolated edge.
        for u in (.0625, .15, .3, .5, .72, .9, .9375):
            z = (1-u)*A+u*B
            dz = c*z
            ga = np.zeros((V, 3))
            gb = np.zeros_like(ga)
            for d in range(3):
                q = np.zeros(4)
                q[d+1] = 1.
                for a, g in ((A, ga), (B, gb)):
                    np.add.at(g[:, d], src, (times(q, a)*dz).sum(1))
                    np.add.at(g[:, d], dst, -(times(a, q)*dz).sum(1))
            eq((1-u)*ga+u*gb, 0.)
            le(np.sum((u*gb)**2), 12*min(u, 1-u)**2*np.sum(dz**2))
            xi = rng.normal(size=(V, 3))
            h = 2.e-6

            def evaluate(t):
                b = gauge(C, tangent(links, t*xi))
                return .5*np.sum(c*((1-u)*A+u*b)**2)

            eq((evaluate(h)-evaluate(-h))/(2*h), u*np.sum(gb*xi), 1.e-8)
            le(2*((1-u)**2+u*u)+12*min(u, 1-u)**2, 4.)
            count += 1
    print('Quaternion  %d nonconstant gauge probes on 81 spatial edges each' % count)


def weighted_heat():
    # Full periodic scalar heat semigroup via its Fourier multiplier. The
    # reference g has its weighted exponential gradient integral scaled to one.
    N = 512
    x = 2*np.pi*np.arange(N)/N
    k = np.fft.fftfreq(N)*N
    rng = np.random.default_rng(200025)

    def derivative(f):
        return np.fft.ifft(1j*k*np.fft.fft(f)).real

    def clock(d, p):
        return (1/p+(d+1)/(d+p)+(1+2/d)*np.log(p/(d+p)))

    n = 0
    for trial in range(12):
        modes = np.arange(1, 4)
        coeff = rng.uniform(-.38, .38, len(modes))
        phases = rng.uniform(-np.pi, np.pi, len(modes))
        kappa = .04+.02*trial
        z = coeff@np.cos(modes[:, None]*x+phases[:, None])
        dz = -(modes*coeff)@np.sin(modes[:, None]*x+phases[:, None])
        eq(derivative(z), dz)
        z -= np.log(np.mean(np.exp(z+kappa*dz**2)))
        g = np.exp(z)
        eq(np.mean(g*np.exp(kappa*dz**2)), 1.)
        for d in (1., 1.5, 3., 11.):
            alpha = 1/d
            T = 4*kappa*((1+2/d)*math.log1p(d)-2)
            eq(T, -4*kappa*clock(d, 1))
            fhat = np.fft.fft(g**(-alpha))

            def u(t):
                return np.exp(alpha*z)*np.fft.ifft(fhat*np.exp(-k*k*t)).real

            def H(t, p):
                return np.log(np.mean(g*u(t)**p))/p

            # Derivative in time via the independent spectral action.
            for p in (1.13, 2., 4., 9.):
                t = T*rng.uniform(.12, .83)
                v = u(t)
                x0 = derivative(np.log(v))
                du = np.exp(alpha*z)*np.fft.ifft(-k*k*fhat*np.exp(-k*k*t)).real
                m = np.mean(g*v**p)
                dt = np.mean(p*g*v**(p-1)*du)
                cost = np.mean(g*v**p*dz**2)
                dpp = np.mean(g*v**p*np.log(v))
                drift = ((p-1)*x0**2+(1+2*alpha-p*alpha)*x0*dz
                         -alpha*(1+alpha)*dz**2)
                eq(-dt/p, np.mean(g*v**p*drift))
                le(dt, p*(1+p*alpha)**2/(4*(p-1))*cost)
                le(kappa*cost, p*dpp-m*np.log(m))
                slope = p*p*(1+p*alpha)**2/(4*kappa*(p-1))
                le(dt/(p*m), slope*(p*dpp-m*np.log(m))/(p*p*m))
                n += 1
            p0 = 11.
            P = np.linspace(p0, 1., 53)
            def moment(p):
                t = 4*kappa*(clock(d, p0)-clock(d, p))
                return H(t, p)
            le(np.diff(list(map(moment, P))), 0.)
            le(H(T, 1.), 0.)
            # OU diagnostic. The same exponent has no unrestricted-time bound.
            le(alpha*(1+alpha)*(1-math.exp(-T)), kappa)
    assert 2*(1-math.exp(-1)) > .1
    print('Heat flow   %d weighted derivatives, 48 characteristics and OU boundary' % n)


def coefficients():
    # Coefficients of log h, log w, log w', log g0, log gs and log a.
    for d in (F(1), F(9, 7), F(2), F(45, 4), F(10**12)):
        for shifted in (0, 1):
            z = 7 if shifted else 5
            t = z-2
            n = (12*d+14 if shifted else 9*d+11)
            s = (15*d+22 if shifted else 9*d+16)/2
            coeff = np.array([
                [F(6, 5), F(-1, 5), 0, 0, 0, -1],
                [F(z+1, z), 0, 0, F(-1, z), 0, F(-t, z)],
                [0, 0, 0, 1+1/d, -1/d, 0],
                [0, 0, F(-1, 2), 0, F(3, 2), -1]], dtype=object)
            weights = np.array([5, 3*z*(d+1), 3*d, 2], dtype=object)/(2*n)
            assert sum(weights) == 1
            assert list(weights@coeff) == [1+1/n, -1/(2*n), -1/(2*n), 0, 0, -s/n]
    assert F(4*12, 128*7)*8 < F(1, 2)
    assert F(2)*(F(1, 3)+F(1, 81)) > F(11, 16)
    assert F(3*56-2*81, 32*81) > F(1, 512)
    assert F(1, 2**30) <= F(3, 4096)**2/512
    for N in range(4096, 80001, 8):
        b = N//1024
        assert 3*N <= 4096*b <= 4*N
    assert (F(5, 8)-F(25*10, 2*256))/20 == F(7, 1024)
    assert (F(15, 16)-F(25*18, 2*256))/20 == F(3, 1024)
    assert 1-F(125, 256) == F(131, 256)
    assert F(125, 256)+F(1, 8) == F(157, 256)
    assert 2*F(13, 16)**2 > 1
    print('Exponents   exact weights for ten parameter sets and both thermal regimes')


def plateau():
    # Frame test on a finite low-energy plateau, including exact ties.
    for M in (2, 3, 7, 13, 100, 7000):
        rate = F(1, M**4)
        a = (1-rate)/(1+(M-1)*rate)
        assert 0 < a < 1 and 2*a*a > 1
        # Exact rate after thresholding. Initial and final reports agree.
        equal, diff = M, M*(M-1)
        assert F(equal+diff*int(1 <= a*a), M**2) == F(1, M)
        assert F(equal+diff*int(1 <= 2*a*a), M**2) == 1
        K = 1+(M-1)*rate
        R = (1+F(M-1, M*M))/K
        assert K <= 1+F(1, M**3) and 1 <= R <= 1+F(1, M)
    # k equal sectors. At the endpoint ties and genuine near-ties remain.
    for k in (1, 2, 3, 11):
        same = np.arange(k)[:, None] == np.arange(k)[None, :]
        for e in (.1, .001, .00001):
            overlap = same.astype(float)+e*(~same)
            eq(np.mean(1 <= 2*overlap**2), 1/k)
    print('Threshold   6 rational near-plateaux and 12 limiting sector tests')


def maxwell():
    # True equilibrium lag. Diagonalise the real-space quadratic form
    # independently of the temporal Fourier formula in the text.
    cases = 0
    z, w = np.polynomial.hermite.hermgauss(32)
    for N, T, k1 in product((16, 32, 64), (2, 8, 48), (0, 1)):
        omega = 2*math.asinh(math.hypot(math.sin(4*math.pi*k1/(N*T)),
                                        math.sin(math.pi/(8*N))))
        mass2 = 4*math.sinh(omega/2)**2
        j = np.arange(N)
        temporal = np.roll(np.eye(N), 1, axis=1)
        precision = (2+mass2)*np.eye(N)-temporal-temporal.T
        lam, v = np.linalg.eigh(precision)
        cov = np.linalg.inv(precision)
        d = mass2+4*np.sin(np.pi*j/N)**2
        eq(np.sort(d), lam)
        C = 1/(2*math.tanh(N*omega/2)*math.sinh(omega))
        eq(cov[0, 0], C)
        r = 1/math.cosh(N*omega/2)
        eq(cov[0, N//2]/C, r)
        for c in (2.**-30, .0005, .04, .3):
            P = (v*np.exp(-c*N*N*lam))@v.T
            lag = P@cov/C
            smooth = np.exp(-c*N*N*d)/d
            u = smooth.sum()/np.sum(1/d)
            antipodal = smooth@((-1.)**j)/np.sum(1/d)
            eq(lag[0, 0], u)
            eq(lag[0, N//2], antipodal)
            assert u < 1+1.e-12 and antipodal > 0
            le(u, math.exp(-c*N*N*mass2))
            # Integrate the negative affinity moment against the exact
            # Gaussian law of the lag difference.
            n = 20
            diff = np.sqrt(4*C*(1-u))*z
            A = np.exp(-r*r*diff*diff/(8*C*(1-r*r)))
            value = w@(A**(-1/n))/np.sqrt(np.pi)
            eq(value, (1-r*r*(1-u)/(2*n*(1-r*r)))**(-.5))
            cases += 1
    # Bounding the continuum lattice sum and retaining a transverse strip.
    for T in (8, 16, 32, 64, 128):
        incl = np.arange(-T//32 if T % 32 == 0 else 0, T//32+1)
        q = 8*np.pi*np.sqrt((incl/T)**2+(1/32)**2)
        le(np.pi/4, q)
        le(q, np.pi*math.sqrt(2)/4)
        c = .03
        j = np.arange(-300, 301)
        d = q[:, None]**2+4*np.pi**2*j*j
        same = np.sum(np.exp(-c*d)/d, axis=1)/(1/np.tanh(q/2)/(2*q))
        opp = (np.exp(-c*d)/d)@((-1.)**j)/(1/np.tanh(q/2)/(2*q))
        le(.5, opp)
        le(opp, same)
        assert np.sum(-.5*np.log1p(-opp**2)) >= .001*T
    print('Maxwell     %d real-space lags and 5 retained transverse strips' % cases)


def controls():
    a, b = 1/math.tanh(math.pi/32), 1/math.tanh(3*math.pi/32)
    for count in (1, 3):
        assert (4*a*b/(a+b)**2)**count < 1
    for k in (1, 3, 27):
        x = np.arange(-200, 201)
        for v in (.05, 1., 20.):
            weight = np.exp(-v*x*x)
            p = weight/weight.sum()
            positive = p > 0
            entropy = -np.sum(p[positive]*np.log(p[positive]))
            eq(entropy, math.log(weight.sum())+v*(p@(x*x)))
            le(weight.sum(), 1+math.sqrt(math.pi/v))
            phase = np.linspace(0., k, 123)
            density = (np.exp(-v*(phase[:, None]-k*x[None, :])**2).sum(1)
                       *k*math.sqrt(v/math.pi))
            le(density.max(), 1+k*math.sqrt(v/math.pi))
    assert F(1, 3)**3/F(1, 2)**6 == F(64, 27)
    for x, y in product((F(1, 2), F(3, 4), F(5, 9)), repeat=2):
        assert (2*x+7*y)*(2*x**3+7*y**3)-(2*x*x+7*y*y)**2 == 14*x*y*(x-y)**2
    widths = [F(3, 2**m) for m in range(1, 24)]
    assert all(a == 2*b for a, b in zip(widths, widths[1:]))
    assert 4*math.pi < 32
    for n in (32, 128, 1024):
        y = np.arange(n)*np.pi/2
        eq(np.sin(y)**2+np.cos(y)**2, 1)
        eq(8*math.sin(math.pi/4)**2, 4)
        assert 4*math.sin(math.pi/n)**2 < 1/math.log(n)
        assert 2*n*math.asinh(math.sin(math.pi/n)) < 2*math.pi
    print('Limits      compact flux, longitudinal scaling, CFT, Ising and UV pairs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    docs()
    coefficients()
    exact()
    paths()
    columns()
    record_shell()
    binary_reports()
    weighted_bridge()
    harmonic_clock()
    quaternion()
    weighted_heat()
    plateau()
    maxwell()
    controls()
    if args.lean:
        lean()

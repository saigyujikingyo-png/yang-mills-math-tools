"""DEC. Deterministic finite conditioning, heat and original face checks."""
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
    s = (HERE / 'README.md').read_text()
    assert re.findall(r'\\tag\{DEC(\w+)\}', s) == list(map(str, range(1, 69)))
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', s, re.M)
    for op, cl in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert s.count(op) == s.count(cl)
        for body in re.findall(re.escape(op) + '(.*?)' + re.escape(cl), s, re.S):
            assert body.count('{') == body.count('}'), body
            assert body.count(r'\begin{') == body.count(r'\end{'), body
    for env in set(re.findall(r'\\begin\{(\w+)\}', s)):
        assert s.count(r'\begin{'+env+'}') == s.count(r'\end{'+env+'}')
    links = re.findall(r'\]\(([^ #)]+)\)', s)
    assert all(not link.startswith('/') and (HERE / link).is_file() for link in links)
    assert s.count('~~~') % 2 == 0
    print('Text      68 DEC formulas, %d local links' % len(links))


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 96
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    p = subprocess.run(['elan', 'run', version, 'lean', '-j1', '-DwarningAsError=true',
                        str(path)], cwd=HERE, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    found = re.findall(r"'Echo197\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    found.extend((n, '') for n in re.findall(
        r"'Echo197\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(n for n, _ in found) == sorted(names)
    for name, dep in found:
        assert not dep or set(dep.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean      %d theorems, 4.32.0, one thread, standard axioms only' % len(names))


def close(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def below(x, y, tol=3e-10):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol), (x, y)


def prob(a):
    return np.asarray(a, float) / np.sum(a)


def partitions(n):
    if n == 0:
        yield ()
        return
    for p in partitions(n-1):
        yield p + ((n-1,),)
        for a in range(len(p)):
            yield p[:a] + (p[a]+(n-1,),) + p[a+1:]


def contact():
    mask = np.array(list(product(range(2), repeat=5)))
    signs = np.array([(-1)**(5-int(x.sum())) for x in mask])
    coeff = [(p, (-1)**(len(p)-1)*math.factorial(len(p)-1)) for p in partitions(5)]
    assert len(coeff) == 52 and sum(abs(q) for _, q in coeff) == 150
    # Nonfactorized positive pinning table. Integrate the first four variables
    # by corners, the last variable by a one-dimensional logistic primitive.
    p = np.array([1+(j*j+7*j+9) % 23 for j in range(32)], float)
    p[0] = 1
    target = signs @ np.log(p)
    assert abs(target) > .1
    for v in (np.array([-2., .7, 1.1, 2.1, -.4]), np.zeros(5), np.arange(5)-2.4):
        q = prob(p*np.exp(mask@v))
        moments = {tuple(np.flatnonzero(x)): np.sum(q[np.all(mask >= x, axis=1)])
                   for x in mask}
        kap = sum(c*math.prod(moments[a] for a in pi) for pi, c in coeff)
        # Log of the multiaffine moment series in square-zero variables.
        f0 = {i: moments[tuple(np.flatnonzero(mask[i]))] for i in range(1, 32)}
        fk = {0: 1.0}
        cumulant = 0.
        for n in range(1, 6):
            nxt = {}
            for i, a in fk.items():
                for j, b in f0.items():
                    if not i & j:
                        nxt[i | j] = nxt.get(i | j, 0.) + a*b
            cumulant += (-1)**(n-1)*nxt[31]/n
            fk = nxt
        close(cumulant, kap)
        close(sum(s * math.log(np.sum(p*np.exp(mask @ (v+38*(2*b-1)))))
                  for s, b in zip(signs, mask)), target)
        for j in range(5):
            code = 1 << (4-j)
            val = sum(signs[i | code] * math.log(p[i | code]/p[i])
                      for i in range(32) if not i & code)
            close(val, target)
    print('CP14      32 pins, 52 partitions, five coordinate integrals')


def heat_basis(mu):
    # Irregular reversible conductances, normalized to bounded rates.
    n = len(mu)
    i, j = np.indices((n, n))
    c = np.sqrt(np.outer(mu, mu)) * np.exp(-abs(i-j))*(1+.13*np.cos(i+j))
    L = (np.diag(c.sum(axis=1))-c)/mu[:, None]
    h = np.sqrt(mu)
    A = h[:, None]*L/h
    close(A, A.T)
    v, U = np.linalg.eigh(A)
    below(-1e-12, v)
    v = np.maximum(v, 0)
    def spectral(g):
        return (U*g[None, :]) @ U.T*h[None, :]/h[:, None]
    def heat(t):
        P = spectral(np.exp(-t*v))
        close(P.sum(axis=1), 1)
        below(0, P)
        return P
    return L, v, U, spectral, heat


def band():
    ncoeff = 0
    for n in (192, 257, 483):
        for p in (3, 4, 6):
            charges = [F(0)]*(2*n+1)
            total = [0]
            for j in range(1, n+1):
                w = j**p
                total.append(total[-1]+w)
                m = j//(8*(p+1))-1
                if m >= 0:
                    for q in range(j, j+m+1):
                        charges[q] += w
                    charges[j] += F(12*j*w, 96*(p+1))
            for q in range(1, 2*n+1):
                assert 4*charges[q] <= total[min(q, n)]
                ncoeff += 1
            I = np.exp(np.linspace(7., .2, 2*n+1))+2
            losses = I[:-1]-I[1:]
            A = np.array(total, float)
            close(np.dot(A[np.minimum(np.arange(1, 2*n+1), n)], losses),
                  np.dot(np.diff(A), I[:n]-I[-1]))
            for m in (3, 9, 15):
                s = n / (11*(1+math.log(n)))
                per = np.array([(losses[j:j+m+1].sum()+12*s*losses[j])/I[j]
                                for j in range(n)])
                cap = (m+1+12*s)*math.log(I[0]/I[-1])
                below(per.sum(), cap)
                below(.1*np.count_nonzero(per > .1), cap)
    assert (12+1)*3 == 39
    for n in (3, 5, 9):
        mu = prob(2+(5*np.arange(n)) % 11)
        _, _, _, _, heat = heat_basis(mu)
        i, b = np.indices((n, 4))
        Q = .4+(i*i+7*i+5*b+i*b) % 11
        Q /= Q.sum(1, keepdims=True)
        q = prob([8, 4, 3, 2])
        J = np.repeat(np.eye(n), 4, axis=0)
        p = (mu[:, None]*Q).ravel()
        Js = J.T*p/mu[:, None]
        close(Js @ J, np.eye(n))
        for time in (.01, .2, 1, 9):
            P = heat(time)
            D = (P@Q/q).ravel()
            defect = p[:, None]*(np.diag(D) - J @ P @ Js)
            close(defect, defect.T)
            below(0, np.linalg.eigvalsh(defect))
            for shift in (.03, .7, 2.):
                inv = np.linalg.inv(P+shift*np.eye(n))
                rem = np.diag(mu)@(inv - Js@np.diag(1/(shift+D))@J)
                close(rem, rem.T)
                below(0, np.linalg.eigvalsh(rem))
    print('DBD       %d exact coefficients, 27 relative sums, 12 lifted forms' % ncoeff)


def recurrence():
    # I, two opened windows H,O, k pairs (D,V); all denominators are evaluated
    # anew. The N hit event here is V=D. No lower-tail premise is imposed.
    pi = (F(2, 9), F(1, 3), F(4, 9))
    H = (F(1, 5), F(2, 3), F(3, 7))
    O = (F(1, 4), F(4, 5), F(1, 2))
    D = (F(2, 5), F(4, 9), F(3, 5))
    V = ((F(1, 4), F(3, 10)), (F(5, 6), F(3, 4)), (F(4, 7), F(1, 5)))
    def bit(p, x):
        return p if x else 1-p
    e = [(1-a)*(1-b)+a*c for a, (b, c) in zip(D, V)]
    cases = 0
    for k in (1, 2, 3):
        dist = [F(0)]*(k+1)
        for h, o, *ds in product(range(2), repeat=k+2):
            prior = [pi[i]*bit(H[i], h)*bit(O[i], o) for i in range(3)]
            row = [prior[i]*math.prod(bit(D[i], d) for d in ds) for i in range(3)]
            for vs in product(range(2), repeat=k):
                cur = row.copy()
                ratios = [F(1)]*3
                for d, v in zip(ds, vs):
                    q = [bit(V[i][d], v) for i in range(3)]
                    out = [a*b for a, b in zip(cur, q)]
                    den = sum(out)/sum(cur)
                    for i in range(3):
                        ratios[i] *= q[i]/den
                    cur = out
                dist[sum(d == v for d, v in zip(ds, vs))] += sum(cur)
                for i in range(3):
                    assert ratios[i] == (cur[i]/sum(cur))/(row[i]/sum(row))
                    assert ratios[i] <= sum(row)/row[i]
                    cases += 1
        assert sum(dist) == 1
        tails = [sum(dist[a:]) for a in range(1, k+1)]
        assert sum(tails) == k*sum(a*b for a, b in zip(pi, e))
        for a, p in enumerate(tails, start=1):
            assert p == sum(pi[i]*math.comb(k, j)*e[i]**j*(1-e[i])**(k-j)
                            for j in range(a, k+1) for i in range(3))
        assert F(63, 100)*sum(pi[i]*min(1, k*e[i]) for i in range(3)) <= tails[0]
    # Signed L1 row repair and a genuinely signed rank-two separation.
    for p, b, m in product(range(11), range(11), range(22)):
        assert 10*(p-b) <= abs(10*p-m*b) + abs(10*(10-p)-m*(10-b))
    for n in (4, 7, 19):
        joint = .95*np.eye(n)/n+.05/n**2
        f = np.linspace(-1, 1, n)
        table = (1+2*np.outer(f, f))/n**2
        assert table.min() < 0 and np.linalg.matrix_rank(table) == 2
        for z in (1, 2, 3):
            below(joint[np.log(n*n*joint) >= z].sum(),
                  np.abs(joint-table).sum()+2*math.exp(-z))
    print('RC        %d rational posterior chains, binomial tails, signed row cost' % cases)


def spectral_test():
    tested = 0
    # X and B really depend on one another even conditional on I.
    for n in (5, 13, 37):
        i, x, b = np.indices((n, n, n))
        law = (1.3+np.sin(.73*i))*(.05/n+(i == x))*(
            .04/n+(i == b))*(1.1+.5*np.cos(x+b))
        law[0] *= 1e-6
        law = prob(law)
        mu = law.sum((0, 2))
        pb = law.sum((0, 1))
        pi = law.sum((1, 2))
        theta = law.sum(2).T / mu[:, None]
        w = law.sum(0)/np.outer(mu, pb)
        r = law.sum(1)/np.outer(pi, pb)
        assert np.max(abs(w-theta@r)) > 1e-4
        close(w@pb, 1)
        close(mu@w, 1)
        close(pi@r, 1)
        u = np.sqrt(.995*theta+.005/n)
        eta = np.sum(mu[:, None]*abs(theta-u*u))
        norm = mu@(u*u)
        f = u*np.minimum(1., np.sqrt(pi/norm))
        assert np.max(norm/pi) > 100
        below(mu@(f*f), pi)
        below(np.sum(mu[:, None]*(np.sqrt(theta)-f)**2), 2*eta)
        L, v, U, spectral, heat = heat_basis(mu)
        energy = np.sum(mu[:, None]*u*(L@u))
        measure = np.sum((U.T@(np.sqrt(mu[:, None])*f))**2, axis=1)
        below(v@measure, energy)
        below(np.sum(mu[:, None]*f*(L@f)), energy)
        for time in (.01, .27, 2.7, 17.):
            P = heat(time)
            G = P@w
            D = mu@(w*G)
            close((law.sum(0)*G).sum(0)/pb, D)
            close(P.T@law.sum(0), G*np.outer(mu, pb))
            below(1, D)
            below(mu@(w*(heat(2*time)@w)), D)
            close(mu@((P@w)**2), mu@(w*(heat(2*time)@w)))
            z = .2*math.log(n)
            lam = z/time
            T = spectral((v <= lam).astype(float))
            low = T@f
            close(T@low, low)
            bad = G <= math.exp(z)
            for col in range(n):
                lhs = (mu*w[:, col]*bad[:, col])@(low*low)
                below(lhs, math.exp(z+time*lam)*(mu@(f*f)))
            high = np.sum(mu[:, None]*(f-low)**2)
            close(high, np.sum(measure[v > lam]))
            below(high*lam, energy)
            tiny = np.sum(law.sum(2).T[theta < math.exp(-1)])
            missed = np.sum(law*((r[:, None, :] >= math.exp(4*z)) & bad[None, :, :]))
            below(missed, tiny+16*eta+4*math.exp(1-2*z)+8*high)
            # Check the two branches before loss of constants.
            poor = np.abs(low) < np.sqrt(theta)/2
            below(np.sum(law.sum(2).T[poor]), 16*eta+8*high)
            h = np.maximum(f-math.exp(-1), 0)
            h[:, pi > math.exp(-4*z)] = 0
            below(np.sum(mu[:, None]*h*(L@h)), energy)
            below(np.sum(mu[:, None]*(T@h)**2),
                  min(1., np.count_nonzero(v <= lam)*math.exp(2-4*z)))
            for base in (.000013, .2, 1., 4.):
                levels = base*2.**np.arange(24)
                weights = ((levels[:, None] < time*v)*levels[:, None]).sum(axis=0)
                below(weights, 2*time*v)
                below(measure@weights, 2*time*energy)
            tested += 1
    print('Spectrum  %d tilted heat tables, repaired prior columns and dyadic energy' % tested)


def cooling():
    mu = prob([3, 5, 8, 11])
    Q = np.array([[18, 2, 1], [5, 4, 2], [1, 5, 16], [2, 17, 2]], float)
    Q /= Q.sum(1, keepdims=True)
    _, _, _, _, heat = heat_basis(mu)
    w = Q/(mu@Q)
    tests = 0
    for dt in (.07, .4, 2.3):
        K = heat(dt)
        M = np.array([heat(j*dt)@w for j in range(4)])
        for b in range(3):
            values = []
            for path in product(range(4), repeat=4):
                p = mu[path[0]]*w[path[0], b]*math.prod(
                    K[path[j], path[j+1]] for j in range(3))
                m = np.array([M[j, q, b] for j, q in enumerate(path)])
                values.append((path, p, m[-1]/m))
            close(sum(p*x for _, p, x in values), np.ones(4))
            for j in range(3):
                sums = {}
                for path, p, x in values:
                    key = path[j+1:]
                    sums[key] = sums.get(key, 0.)+p*(x[j]-x[j+1])
                close(list(sums.values()), 0.)
                tests += len(sums)
            for a in (1.01, 1.3, 1.9, 4.7):
                below(sum(p for _, p, x in values if x.max() >= a), 1/a)
            for j in range(4):
                close(heat(j*dt)@M[j, :, b], heat(2*j*dt)@w[:, b])
    for m in (5, 17, 128):
        s = .5*math.log(m)
        a = math.exp(-s)
        P = np.full((m, m), (1-a)/m)+a*np.eye(m)
        close(m*np.diag(P), 1+(m-1)*a)
        close(np.sum(P*np.eye(m))/m, a+(1-a)/m)
        close(m*P[0, 1], 1-a)
        joint = np.zeros((m, m))
        for x, y in product(range(m), repeat=2):
            joint[x, y] = m/m**3
        close(joint, np.outer(joint.sum(1), joint.sum(0)))
        for h, o in ((0, 1), (m//2, 0)):
            count = np.zeros((m, m))
            for i in range(m):
                count[(h+i) % m, (o+i) % m] += 1/m
            close(count[count > 0] / np.outer(count.sum(1), count.sum(0))[count > 0], m)
    print('Cooling   %d reverse conditional identities, point readback counterexample' % tests)


def frame(t):
    w, x, y, z = t
    out = np.array([[-x, -y, -z], [w, -z, y], [z, w, -x], [-y, x, w]])
    close(out.T@out, np.eye(3))
    close(out.T@t, np.zeros(3))
    return out


def slice_score():
    # Positive one-face kernel on unit quaternions. The four conjugations
    # form an orthogonal projection of exp(beta <T,Y>) onto invariant columns.
    n = 11
    T = np.array([[math.cos(j*.42), math.sin(j*.91), math.sin(j*1.27),
                   math.cos(j*2.19)] for j in range(n)])
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    R = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]])
    Y = T[:, None, :]*R[None, :, :]
    a = np.array([.3, .2, -.1, .1])
    i, j = np.indices((n, 4))
    f = .1+(1+3*i+5*j+i*j) % 7
    f /= np.linalg.norm(f, axis=0)
    f[:, -1] = 0
    alpha = prob([13, 3, 9, 1])
    tests = 0
    for beta in (.3, 1.2, 3.5):
        def kernel(t):
            return np.exp(beta*(np.einsum('yga,a->yg', Y, t)+a@t+(T@a)[:, None]))
        K = np.array([kernel(t) for t in T])
        W = K.sum(2)
        close(W, W.T)
        roots = np.linalg.eigvalsh(W)
        below(0, roots)
        W /= roots[-1]
        for length in (8, 16, 32):
            psi = np.linalg.matrix_power(W, length//4-1)@(f*np.sqrt(alpha))
            d = np.linalg.norm(psi, axis=1)
            v = W@psi
            g = W@d
            q = np.linalg.norm(v, axis=1)
            u = v/g[:, None]
            below(q, g)
            gap = (g@g-q@q)
            below(gap, (psi**2).sum()-(v**2).sum())
            below(gap, 8/length)
            m = prob((.4+T[:, 0]**2)*g**2)
            cost = 0.
            for idx, t in enumerate(T):
                B = frame(t)
                def read(y):
                    J = kernel(y).sum(1)
                    return J@psi/(J@d), math.log(J@d)
                val, logg = read(t)
                close(val, u[idx])
                p = prob(kernel(t)*d[:, None])
                scores = beta*((Y+a)@B)
                mean = np.einsum('ij,ijk->k', p, scores)
                centered = scores-mean
                Gamma = np.einsum('ij,ijk,ijl->kl', p, centered, centered)
                grad = np.einsum('ij,ijk,il->kl', p, centered, psi/d[:, None])
                inv = np.linalg.inv(beta*np.eye(3)+Gamma)
                loc = np.sum(grad*(inv@grad))
                below(loc, 1-u[idx]@u[idx])
                A = g[idx]**2/(g[idx]**2+m[idx])*beta*inv
                below(np.linalg.eigvalsh(A), 1.)
                cost += m[idx]*np.sum(grad*(A@grad))/beta
                eps = 1e-4
                for k in range(3):
                    y0 = math.cos(eps)*t
                    dy = math.sin(eps)*B[:, k]
                    plus, lp = read(y0+dy)
                    minus, lm = read(y0-dy)
                    close((plus-minus)/(2*eps), grad[k], 3e-7)
                    Hess = Gamma[k, k]-beta*np.sum(p*((Y+a)@t))
                    close((lp+lm-2*logg)/eps**2, Hess, 2e-6)
                    tests += 1
            below(cost, gap)
    # Periodic integral version of the score trace identity on a great circle.
    z = np.arange(640)*2*math.pi/640
    y = np.arange(7)*2*math.pi/7+.13
    for beta in (.7, 3., 6.):
        k = np.exp(beta*np.cos(z[:, None]-y))*np.arange(1, 8)
        score = -beta*np.sin(z[:, None]-y)
        g = k.sum(1)
        grad = (k*score).sum(1)
        curv = -beta*np.cos(z[:, None]-y)
        cov = (k*score**2).sum(1)/g-(grad/g)**2
        close(np.sum(g*g*cov), -np.sum(g*(k*curv).sum(1))-2*(grad@grad), 2e-11)
    print('Slice     %d S³ score and Hessian directions, three circle integrals' % tests)


def bridge():
    # Exact two-point endpoints with a continuous Gaussian bridge between them.
    x = np.array([-1., 1.])
    z = np.linspace(-7, 7, 8193)
    dz = z[1]-z[0]
    cases = 0
    for beta in (.7, 1.9, 4.):
        left, right = np.array([2., 5.]), np.array([9., 4.])
        joint = prob(np.outer(left, right)*np.exp(beta*np.outer(x, x)))
        Mx = 1.
        My = np.sum(joint**2/joint.sum(0))
        def values(u):
            sig2 = u*(1-u)/beta
            m = (1-u)*x[:, None]+u*x[None, :]
            k = np.exp(-.5*(z-m[:, :, None])**2/sig2)/math.sqrt(2*math.pi*sig2)
            close(dz*k.sum(axis=2), 1.)
            q = np.einsum('ij,ijz->z', joint, k)
            h = left[:, None]*np.exp(-beta*(z-x[:, None])**2/(2*u))
            posterior = h/h.sum(axis=0)
            pred = dz*np.einsum('iz,jkz->ijk', posterior, k)
            close(pred.sum(axis=0), 1.)
            M = dz*np.sum(q*np.sum(posterior**2, axis=0))
            close(M, np.sum(joint[0]*pred[0, 0])+np.sum(joint[1]*pred[1, 1]))
            derivative = (2*beta/u)*posterior[0]*posterior[1]
            dM = 2*dz*(q@(derivative**2))/beta
            below(My, M)
            below(M, Mx)
            return M, dM
        for u in (.25, .37, .5, .64, .75):
            du = 1e-5
            numerical = (values(u-du)[0]-values(u+du)[0])/(2*du)
            close(numerical, values(u)[1], 4e-8)
            cases += 1
    # The cost is evaluated before choosing a starting position.
    intervals = 0
    for n in (11, 24, 67):
        for exponent in (1, 3, 7):
            costs = ((np.arange(n)+1)**exponent).astype(float) / n**exponent
            for ell in range(1, n//2+1):
                starts = np.arange(0, n-ell+1, 2)
                total = [costs[j:j+ell].sum() for j in starts]
                below(sum(total), ell*costs.sum())
                below(min(total), 4*ell*costs.sum()/n)
                first = starts[int(np.argmin(total))]
                a = np.zeros((ell, n+1))
                for j in range(ell):
                    t = first+j
                    a[j, t:t+2] = np.sqrt(costs[t])*np.array([.6, .8])
                below(np.sum(a.mean(0)**2), 2*min(total)/ell**2)
                intervals += 1
    print('Bands     %d bridge derivatives, %d interval and overlap bounds' % (cases, intervals))


def twin():
    # Discrete Y_left -> Z -> Y_right, attached stochastic frame observations.
    # Verify direction reversal, conditional projection and the heat cost.
    def channel(n, m, a):
        i, j = np.indices((n, m))
        M = .2+(1.3+np.cos(i*.7+j*.37+a))**2
        return M/M.sum(1, keepdims=True)
    count = 0
    for n in (3, 5, 7):
        p = prob(np.arange(1, n+1)**1.5)
        K, T = channel(n, n+1, .5), channel(n+1, n+2, -.7)
        H, B = channel(n, 4, .1), channel(n+2, 5, .8)
        joint = (p[:, None]*K)[:, :, None]*T[None, :, :]
        mu = joint.sum(axis=1)
        ph = joint.sum(2).T@H / joint.sum((0, 2))[:, None]
        pb = T@B
        bridge = joint/mu[:, None, :]
        h = np.einsum('ijk,jl->ikl', bridge, ph)
        v = np.einsum('ijk,jl->ikl', bridge, pb)
        q = np.broadcast_to(B, v.shape)
        close(np.einsum('ij,ija,ijb->ab', mu, h, q), H.T@mu@B)
        # Replacing the real conditional output by the averaged backward
        # bridge does not preserve the input-output law.
        assert np.linalg.norm(np.einsum('ij,ija,ijb->ab', mu, h, v)-H.T@mu@B) > 1e-8
        mright = np.sum(mu.sum(0)[:, None]*B**2)
        mleft = np.sum(p[:, None]*(K@T@B)**2)
        mz = np.sum(joint.sum((0, 2))[:, None]*pb**2)
        delta = np.sum(mu[:, :, None]*(v-q)**2)
        below(delta, mright-mz)
        below(mright-mz, mright-mleft)
        u = mu.ravel()
        L, _, _, _, heat = heat_basis(u)
        H0 = h.reshape(len(u), -1)
        H1 = H0[:, np.arange(5) % 4]
        V, Q = v.reshape(len(u), -1), q.reshape(len(u), -1)
        a = np.sum(u[:, None]*H1*(L@H1))
        b = np.sum(u[:, None]*V*(L@V))
        for s in (.01, .2, .7, 2., 36.):
            d = H1-heat(s)@H1
            diff = abs(np.sum(u[:, None]*d*Q))
            below(diff, s*math.sqrt(a*b)+math.sqrt(s*a*delta))
            count += 1
    print('Twin      %d two-way bridge estimates with the true downstream kernel' % count)


def controls():
    a, b = [1/math.tanh(j*math.pi/32) for j in (1, 3)]
    for colors in (1, 3):
        assert (4*a*b/(a+b)**2)**colors < 1
    L = 2**16
    frequency = 2*L*math.asinh(math.sin(math.pi/L))
    close(frequency, 2*math.pi, 2e-9)
    assert 2*frequency < 32 and frequency/1024 < .007
    assert F(1, 3)**3 / (F(1, 2)**3)**2 == F(64, 27)
    for a, b in product((2, 5), (3, 7)):
        x, y = F(2, 7), F(5, 9)
        tr = [a*x**j+b*y**j for j in (1, 2, 3)]
        assert tr[0]*tr[2]-tr[1]**2 == a*b*x*y*(x-y)**2 > 0
    assert 2-40*F(1, 20) == 0
    close(8*math.sin(math.pi/4)**2, 4)
    assert 4*math.sin(math.pi/L)**2*math.log(L) < 1e-6
    print('Controls  U(1), Maxwell shapes, two roots, formal coefficient, UV')


def radial():
    # Synthetic reversible heat baths. Pinning the middle disconnects the arms.
    # Check every entry in the Duhamel identity by exact spectral integration.
    cases = 0
    for n in (5, 6, 7):
        Y = np.array(list(product((-1, 1), repeat=n)))
        m = len(Y)
        pin = n//2
        mu = prob(np.exp(.71*np.sum(Y[:, :-1]*Y[:, 1:], axis=1)+.13*Y@np.cos(np.arange(n))))
        idx = np.arange(m)
        L = np.zeros((m, m))
        K = np.zeros_like(L)
        for j in range(n):
            flip = idx ^ (1 << (n-1-j))
            rate = mu[flip]/(mu+mu[flip])
            P = np.diag(rate)
            P[idx, flip] = -rate
            L += P
            if j == pin:
                K = P
        L0 = L-K
        h = np.exp(.4*np.outer(Y[:, 0], np.arange(-3, 4)))
        q = np.exp(.55*np.outer(Y[:, -1], np.arange(-4, 5)))
        h /= h.sum(1, keepdims=True)
        q /= q.sum(1, keepdims=True)
        input_joint = h.T@(mu[:, None]*q)
        # Every derivative up to order n-1 cancels; the next is nonzero.
        z = q
        for j in range(1, n+1):
            z = L@z
            mat = h.T@(mu[:, None]*z)
            if j < n:
                close(mat, np.zeros_like(mat))
            else:
                assert np.linalg.norm(mat) > 1e-7
        a = np.sqrt(mu)
        A, A0 = (a[:, None]*u/a for u in (L, L0))
        close(A, A.T)
        close(A0, A0.T)
        d, V = np.linalg.eigh(A)
        d0, V0 = np.linalg.eigh(A0)
        H = a[:, None]*h
        Q = a[:, None]*q
        M = V0.T@(A-A0)@V
        # Compress the middle two spins and compare to autonomous heat there.
        partial = (2*(Y[:, pin] > 0)+(Y[:, pin+1] > 0)).astype(int)
        J = np.eye(4)[partial]
        J = a[:, None]*J/np.sqrt(mu@J)
        close(J.T@J, np.eye(4))
        b, R = np.linalg.eigh(J.T@A@J)
        for s in (.2, .7, 3., 8.):
            P = (V*np.exp(-s*d))@V.T
            P0 = (V0*np.exp(-s*d0))@V0.T
            close(H.T@P0@Q, input_joint)
            actual = H.T@P@Q
            diff = d0[:, None]-d[None, :]
            vals = np.broadcast_to(s*np.exp(-s*d), diff.shape).copy()
            np.divide(np.exp(-s*d)-np.exp(-s*d0[:, None]), diff, out=vals,
                      where=np.abs(diff) > 1e-8)
            correction = -(H.T@V0)@(vals*M)@(V.T@Q)
            close(actual-input_joint, correction)
            found = np.sign(actual-input_joint)
            close(np.sum(found*correction), np.abs(actual-input_joint).sum())
            # Both joint tables have exactly the same two marginals.
            close(actual.sum(0), input_joint.sum(0))
            close(actual.sum(1), input_joint.sum(1))
            assert np.linalg.norm(J.T@P@J-(R*np.exp(-s*b))@R.T) > 1e-6
            # The true cooled likelihood times the product law reconstructs
            # the joint, even if the old joint is used only as a test.
            w = (P@Q)/a[:, None]/(mu@q)
            close(h.T@((mu[:, None]*w)*(mu@q)), actual)
            old = input_joint/np.outer(mu@h, mu@q)
            for t in (.03, .1, .25):
                cut = old >= math.exp(1.5*t)
                flag = h@cut
                bad = np.sum(mu[:, None]*(mu@q)*flag*w*(w < math.exp(t)))
                below(bad, math.exp(-.5*t))
            cases += 1
    # Iterate one signed row on a positive nearest-neighbour matrix to
    # test the factorial coefficient and the integrable endpoint factor.
    for n in (5, 13, 37):
        A = np.diag(np.cos(np.arange(n)))+np.diag(np.ones(n-1), 1)
        A += np.diag(-.2*np.ones(n-1), -1)
        B = np.abs(A)
        z = np.eye(n)[:, -1]
        C = np.max(B.sum(1))
        for k in range(n-1):
            close(z[0], 0.)
            z = B@z
        assert z[0] > 0
        for r in range(1, n+1):
            for t in (.003, .1, 1., 2.):
                exact = C**r*(t**r/math.factorial(r)
                              + t**(r-.5)*math.gamma(.5)/math.gamma(r+.5))
                upper = (C*t)**r*(1+2*r/math.sqrt(t))/math.factorial(r)
                below(exact, upper)
    print('Radial    %d pinned spectral identities, two-layer compression differs' % cases)


def propagation():
    # Weighted one-form comparison for a finite Gaussian chain with vector
    # endpoints. Strong within-end couplings must vanish from the defect.
    count = 0
    for n in (9, 17, 33):
        m = 2*n
        rho = np.repeat(np.minimum(np.abs(np.arange(n)-n//2), n//3), 2)
        A = np.zeros((m, m))
        for j in range(m-2):
            v = np.eye(m)[j]-np.eye(m)[j+2]
            A += (.8+.2*math.cos(j))*np.outer(v, v)
        for j in range(n):
            v = np.eye(m)[2*j]-.7*np.eye(m)[2*j+1]
            A += (.5+.2*math.sin(j))*np.outer(v, v)
        g = np.zeros((m, 3))
        g[-2:] = np.array([[1, 0, .6], [0, .2, .4]])
        for scale in (1., 1e3, 1e5):
            J = A.copy()
            for p in ((0, 1), (-1, -2)):
                v = np.eye(m)[p[0]]+.5*np.eye(m)[p[1]]
                J += scale*np.outer(v, v)
            d, V = np.linalg.eigh(J)
            below(-1e-9, d)
            for sigma in (.07, .25, .8):
                Z = np.exp(-sigma*rho)
                defect = (Z[:, None]-Z)**2*J/2
                close(defect, (Z[:, None]-Z)**2*A/2)
                scaled = defect/np.outer(Z, Z)
                below(np.max(np.abs(scaled).sum(1)), 2*sigma**2)
                for s in (.1, 1., 5.):
                    val = (V*np.exp(-s*d))@V.T@g
                    lhs = np.sum((Z[:, None]**2*val)*(J@val))
                    zval = Z[:, None]*val
                    rhs = np.sum(zval*(J@zval))
                    close(lhs-rhs, np.sum(val*(defect@val)), 5e-9)
                    below(rhs-lhs, 2*sigma**2*np.sum(zval*zval), 5e-9)
                    below(np.linalg.norm(val[rho == 0]), np.linalg.norm(g)*
                          math.exp(-sigma*(n//3)+2*sigma*sigma*s), 1e-8)
                    count += 1
    cutoffs = 0
    for n in (17, 41, 67):
        r0 = n//4
        rho = np.clip(np.arange(n)-n//2, 0, r0)
        chi = np.minimum(1., 2*(1-rho/r0))
        B = np.diff(np.eye(n), axis=0)
        A = B.T@B+.04*np.eye(n)
        d, V = np.linalg.eigh(A)
        initial = np.zeros(n)
        initial[-1] = 1.
        # alpha is the gradient of a linear function under N(0,A^{-1}).
        total = np.sum((V.T@initial)**2/(2*d))
        close(total, np.linalg.inv(A)[-1, -1]/2)
        for sigma in (.1, .33, .8, 1.):
            Z = np.exp(-sigma*rho)
            T = Z*chi
            close(T*initial, 0.)
            for s in (.1, 1., 3., 12.):
                alpha = (V*np.exp(-s*d))@V.T@initial
                M = np.linalg.norm(T*alpha)**2
                dM = -2*((T*T*alpha)@(A@alpha))
                below(dM, 64*sigma**2*M+256/r0**2*math.exp(-sigma*r0)*(alpha@alpha))
                below(np.sum(alpha[rho == 0]**2), M)
                cutoffs += 1
    print('Cutoff    %d zero-initial weighted energies and finite time derivatives' % cutoffs)
    # Classifying equality on an arbitrarily large alphabet has a unit
    # Hilbert factor despite full rank. Constant and stripe tests also fit.
    n = 17
    Z = np.eye(n)
    r = np.arange(n)
    for U, V in ((Z, Z), (Z, Z[(r+3) % n]), (Z[r % 4], Z[(2*r) % 4])):
        test = U@V.T
        below(np.linalg.norm(U, axis=1), 1)
        below(np.linalg.norm(V, axis=1), 1)
        close(test, test.astype(bool).astype(float))
        H = prob((r[:, None]+r+3) % 11+1.)
        Q = prob((r[:, None]*r+7) % 8+1.)
        close(H@test@Q.T, (H@U)@(Q@V).T)
    print('Weighted  %d one-form estimates, endpoint blocks through 10^5' % count)


def incidence():
    for p in (3, 5, 7, 11, 17):
        x, y = np.indices((p, p)).reshape(2, -1)
        M = ((y[:, None]-x[:, None]*x-y) % p == 0).astype(float)
        N = p*p
        close(M.sum(0), p)
        close(M.sum(1), p)
        close(M@M.T, p*np.eye(N)+1-(x[:, None] == x))
        close(np.linalg.norm(M-1/p, 2), math.sqrt(p))
        pos = (1-1/p)*M/(N*p)+1/(p*N*N)
        close(pos.sum(1), 1/N)
        close(pos.sum(0), 1/N)
        marked = np.log(N*N*pos) >= math.log(p)/2
        close(marked, M.astype(bool))
        close(pos[marked].sum(), 1-1/p+1/p**2)
        u = np.column_stack([np.sin(.7*x+y), np.cos(.7*x+y)])
        v = np.column_stack([np.sin(.4*y-x), np.cos(.4*y-x)])
        radius = np.sum((pos-1/N**2)*(u@v.T))
        below(abs(radius), (1-1/p)/math.sqrt(p))
        below(.5*math.sqrt(p), (pos[marked].sum()-1/p)*math.sqrt(p)/(1-1/p))
    print('Incidence 5 strictly positive tables, large posterior and costly tests')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    docs()
    contact()
    band()
    recurrence()
    spectral_test()
    cooling()
    slice_score()
    bridge()
    radial()
    propagation()
    twin()
    incidence()
    controls()
    if args.lean:
        lean()


if __name__ == '__main__':
    main()

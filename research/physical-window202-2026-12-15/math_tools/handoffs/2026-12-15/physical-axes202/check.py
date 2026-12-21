"""Deterministic finite checks for AX. No Wilson ensembles are generated."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    src = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(src)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Axes202\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Axes202\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', src.read_text(), flags=re.MULTILINE))
    assert len(results) == 49
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('AX Lean declarations', len(results))


def close(a, b, atol=2e-10):
    np.testing.assert_allclose(a, b, atol=atol, rtol=atol)


def ising(n, spatial, vertical, field):
    states = np.array(list(product((-1., 1.), repeat=n)))
    potential = spatial * (states*np.roll(states, 1, axis=1)).sum(1) + field*states.sum(1)
    kernel = np.exp(vertical*(states@states.T)
                    + (potential[:, None]+potential[None, :])/2)
    return states, kernel


def matrix_power(k, n):
    return np.linalg.matrix_power(k, n)


def raw_report(spins, a, b):
    # Two endpoint projections, each onto a pair of spins.
    return (spins[:, a]+2*spins[:, b]+3).astype(int)//2


def physical_axes():
    """Spin table as a finite positive two-axis check, not a continuum model."""
    count = tilt = spectral = 0
    for x in (4, 5, 6):
        for jx, jt, field in ((.17, .23, .11), (.33, .29, -.08)):
            q, kt = ising(x, jx, jt, field)
            wt, vt = np.linalg.eigh(kt)
            assert wt.min() > 0
            for a, b in ((1, 3), (2, 2), (2, 3), (3, 3)):
                s = a+b
                u, kx = ising(s, jt, jx, field)
                t1, t2 = matrix_power(kt, a), matrix_power(kt, b)
                total = (t1*t2).sum()
                close(total, np.trace(matrix_power(kx, x)))
                raw = raw_report(q, 0, 1)
                law_t = np.bincount((raw[:, None]+4*raw[None, :]).ravel(),
                                    (t1*t2).ravel()/total, minlength=16)
                # Consecutive x sites are observed at two specified heat times.
                observed = ((u[:, 0]+1)/2+4*(u[:, a]+1)/2).astype(int)
                law_x = np.bincount((observed[:, None]+2*observed[None, :]).ravel(),
                                    (kx*matrix_power(kx, x-1)).ravel()/total, minlength=16)
                close(law_t, law_x)
                # Independently reopen the x transfer, with an unobserved
                # one-step buffer on each side and a positive closing arc.
                wx, vx = np.linalg.eigh(kx)
                sx = kx / wx[-1]
                weights = (wx/wx[-1])**(x-3)
                denom = ((wx/wx[-1])**x).sum()
                labels = observed[:, None]+2*observed[None, :]
                for label in range(16):
                    v = sx @ (sx*(labels == label)) @ sx
                    merged = (weights*np.diag(vx.T@v@vx)).sum()/denom
                    close(merged, law_t[label])
                    count += 1
                # Evaluate AX5 in position and energy bases.
                for mask in range(1, 15):
                    f = 2*((mask >> raw) & 1)-1
                    field_matrix = vt.T@(f[:, None]*vt)
                    def pair(c, d):
                        p = (matrix_power(kt, c)*matrix_power(kt, d))
                        lhs = (f@p@f)
                        rhs = (wt**c)@(field_matrix**2)@(wt**d)
                        close(lhs, rhs)
                        assert rhs >= -1e-10
                        return rhs
                    left = pair(a, b)
                    right = pair(a+2, b+2)
                    middle = pair(a+1, b+1)
                    assert middle**2 <= (1+1e-10)*left*right + 1e-10
                    tilt += 1
                if a == b:
                    logw = np.log(wt)
                    means = (wt**s)/(wt**s).sum()
                    mean = means@logw
                    d = ((vt*(wt**a*(logw-mean)/2))@vt.T)/math.sqrt(total)
                    psi = t1/math.sqrt(total)
                    score = 2*d/psi
                    p = psi**2
                    close((p*score).sum(), 0.)
                    close((p*score**2).sum(), means@((logw-mean)**2))
                    # Slit projection, including the denominator, checked by
                    # independent differencing of the measured probabilities.
                    labels_t = raw[:, None]+4*raw[None, :]
                    def cut(m):
                        return np.bincount(labels_t.ravel(), m.ravel(), minlength=16)
                    def density(t):
                        ht = (vt*(wt**(t/2)))@vt.T
                        return cut(ht*ht/(wt**t).sum())
                    h = 1e-4
                    close((density(s+h)-density(s-h))/(2*h), cut(p*score), 1e-8)
                    assert (cut(p*score)**2/cut(p)).sum() <= (p*score**2).sum()+1e-10
                    spectral += 1
    return count, tilt, spectral


def exact_budgets():
    count = trunc = 0
    for n, m, r in product(range(18), range(15), range(7)):
        h, v, rho = Q(n, 5), Q(m, 12), Q(r, 6)
        k = h*h+v
        assert (h-rho)**2 <= 2*abs(h-rho)+Q(4, 3)*abs(k-1)
        assert k-h*h-(1-rho*rho) == k-1-(h-rho)**2-2*rho*(h-rho)
        count += 1
    # A nonuniform unit Perron column with disjoint components and a
    # residual direction. V can take arbitrary signs on that direction.
    for n in range(2, 15):
        v = np.array([2*n, n*n-1], dtype=float)/(1+n*n)
        u = np.array([n*n-1, -2*n], dtype=float)/(1+n*n)
        q = np.zeros((5, 2))
        q[:2, 0], q[2:4, 1] = v, [0.6, 0.8]
        close(q.T@q, np.eye(2))
        for d in (1/2, 1/7, 1/16):
            for j in (1, 3, 9):
                proj = q@q.T
                opening = proj + d**j*(np.eye(5)-proj)
                f = np.diag([-.3, -.3, .7, .7, -.9])
                insert = opening@f
                for direction in (np.array([*u, 0., 0., 0.]),
                                  np.array([0., 0., 0., 0., 1.]),
                                  np.array([1., 1., -1., -1., 2.])/math.sqrt(8)):
                    close(direction@direction, 1.)
                    target = (q.T@direction)**2 @ np.array([-.3, .7])
                    assert abs(direction@insert@direction-target) <= d**j+1e-13
                    for M in (2., 4., 10., 100.):
                        keep = np.abs(direction)[:, None] <= M*q
                        lost = np.abs(direction)[:, None]*(~keep)
                        assert ((q*lost).sum(axis=0) <= 1/M+1e-13).all()
                        trunc += 1
    return count, trunc


def hidden_sum():
    """Exact finite thermal family on a nonlocal sum code, AX48 in the text."""
    masks = zeros = 0
    for L, b in ((2, 3), (3, 2), (4, 1)):
        B = 2**b
        states = np.array(list(product(range(B), repeat=L)))
        h = np.bitwise_xor.reduce(states, axis=1)
        target = np.bitwise_xor(h[:, None], h[None, :])
        parity = np.vectorize(int.bit_count, otypes=[int])(target.astype(object))
        multiplicity = B**(L-1)
        def heat(t):
            u = 2.**(-t)
            return ((1+u)**(b-parity)*(1-u)**parity)/(B*multiplicity)
        close(heat(1)@heat(2), heat(3))
        for s, v in ((2, 4), (4, 8), (2, 6)):
            p, q = heat(s/2), heat(v/2)
            close((p*p).sum(), (1+2.**(-s))**b)
            close((q*p).sum(), (1+2.**(-(s+v)/2))**b)
            for mask in range((1 << L)-1):
                keep = [j for j in range(L) if (mask >> j) & 1]
                code = sum((states[:, j]*B**i for i, j in enumerate(keep)),
                           np.zeros(len(h), dtype=int))
                n = B**len(keep)
                idx = code[:, None]+n*code[None, :]
                joint = np.bincount(idx.ravel(), weights=(p*q).ravel(), minlength=n*n)
                close(joint/(p*q).sum(), np.full(n*n, 1/(n*n)))
                # Conditional Gram for all b+1 different parity weights.
                table = np.bincount(((b+1)*idx+parity).ravel(),
                                    minlength=(b+1)*n*n).reshape(n*n, b+1)
                assert np.array_equal(table, np.tile(table[0], (n*n, 1)))
                masks += 1
                zeros += table.size
    return masks, zeros


def analytic_grid():
    """Complex heat overlaps for b two-level factors. No approximation of a physical tail."""
    checks = 0
    for b in (512, 1024, 2048):
        # A(s) = log(1+exp(-s)). Use log partition, so no enormous powers.
        def a(z):
            return np.log1p(np.exp(-z))
        step = 12/math.sqrt(b)
        n = int(.86/step)
        z = np.array([1.25+step*(j+1j*k) for j, k in product(range(-n, n+1), repeat=2)])
        zbar = np.conjugate(z)
        middle = (zbar[:, None]+z[None, :])/2
        g = np.exp(b*(a(middle)-(a(z.real)[:, None]+a(z.real)[None, :])/2))
        close(np.diag(g), np.ones(len(z)))
        close(g, np.conjugate(g.T))
        assert (np.abs(g-np.eye(len(z))).sum(1)<.5).all()
        spec = np.linalg.eigvalsh(g)
        assert spec.min() >= .5 and spec.max() <= 1.5
        # Binomial multiplicities by independent stable recurrence.
        j = np.arange(b+1)
        lg = np.r_[0., np.cumsum(np.log((b-j[:-1])/(j[:-1]+1)))]
        vectors = np.exp((lg[:, None]-j[:, None]*z[None, :]-b*a(z.real)[None, :])/2)
        close(vectors.conj().T@vectors, g, 3e-9)
        real_basis = []
        for i, u in enumerate(z):
            if u.imag < 0:
                continue
            real_basis.append(vectors[:, i].real)
            if u.imag > 0:
                real_basis.append(vectors[:, i].imag)
        qr, _ = np.linalg.qr(np.stack(real_basis, axis=1))
        close(qr.T@qr, np.eye(len(z)))
        checks += len(z)**2
    return checks


def menu():
    # Exact two-level thermal parameter. For the root density on a
    # full pair the mismatch count is binomial. Erasing one column
    # makes this count hidden, independently of all retained letters.
    n = 0
    for b in (900, 1800, 3600):
        s = np.arange(1., 2.01, 9/math.sqrt(b))
        k = np.arange(b+1)
        lg = np.r_[0., np.cumsum(np.log((b-k[:-1])/(k[:-1]+1)))]
        u = np.exp(-s/2)
        pr = (1-u)**2/(2*(1+u*u))
        p = np.exp(lg[None, :] + k[None, :]*np.log(pr[:, None])
                   + (b-k[None, :])*np.log1p(-pr[:, None]))
        close(p.sum(1), 1.)
        rho = np.sqrt(p)@np.sqrt(p).T
        logz = np.log1p(np.exp(-s))
        expected = np.exp(b*(np.log1p(np.exp(-(s[:, None]+s[None, :])/2))
                             -(logz[:, None]+logz[None, :])/2))
        close(rho, expected)
        wrong = np.argmax(p, axis=0)[None, :] != np.arange(len(s))[:, None]
        assert ((p*wrong).sum(1) <= rho.sum(1)-1+1e-10).all()
        for i in range(len(s)):
            if i+1 == len(s):
                break
            # Stable likelihood moments, omitting the floating point
            # underflow tail in the denominator only.
            keep = p[i] > 1e-250
            y = np.sqrt(p[i+1, keep]/p[i, keep])
            close(p[i, keep]@y, rho[i, i+1])
            close(p[i, keep]@(y*y), 1.)
        n += len(s)
    return n



def crossings():
    """AX56, AX59-61, AX74-77. Integer incidences and analytic trial roots."""
    t_count = 0
    for counts in (np.array([[1, 0], [2, 1], [1, 1]]),
                   np.array([[0, 2, 1], [1, 0, 0], [0, 1, 2]]),
                   np.array([[2], [1], [3]])):
        for slopes in ((-3, -2, -1), (-3, -3, -1), (-1, -1, -1)):
            beta = np.array([1, 4, 9], dtype=float)/4
            a = np.array(slopes)
            n = counts.sum()
            p = counts.sum(0)/n
            m = counts.sum(1)
            ac = (a@counts)/counts.sum(0)
            mean = (m@a)/n
            var = m@((a-mean)**2)/n
            residual = (counts*(a[:, None]-ac[None, :])**2).sum()/n
            # Check disintegration with exact integer/rational arithmetic.
            residual_q = sum(Q(int(counts[i, j]), int(n)) *
                             (Q(slopes[i])-Q(int(a@counts[:, j]), int(counts[:, j].sum())))**2
                             for i, j in product(range(3), range(counts.shape[1])))
            close(residual, float(residual_q))
            close(var, residual + p@((ac-mean)**2))
            for T in (5, 13, 31, 57):
                def terms(h):
                    return np.exp(T*(a*h+beta*(h*h/2)))
                def logz(h):
                    return math.log(m@terms(h))
                def y(h):
                    return (terms(h/2)@counts)/counts.sum(0)/math.sqrt(m@terms(h)/n)
                def law(h):
                    return (terms(h)@counts)/(m@terms(h))
                step = 5.e-6/T
                close((y(step)-y(-step))/(2*step), T*(ac-mean)/2, 1.e-7)
                close((law(step)-law(-step))/(2*step), T*p*(ac-mean), 1.e-7)
                h = .001/T
                d2 = (-logz(2*h)+16*logz(h)-30*logz(0)+16*logz(-h)-logz(-2*h))/(12*h*h)
                close(d2, T*T*var+T*(beta@m/n), 5.e-7)
                for delta in (0., 1/T, -1/T, 1/math.sqrt(T)):
                    f = (terms(delta/2)@counts)/math.sqrt(n*(m@terms(delta)))
                    close(y(delta)*p, f)
                    assert (y(delta)**2 <= law(delta)/p + 1e-10).all()
                    t_count += 1
    return t_count


def signed_projections():
    """Five spectral columns. Resolve repeated labels and invisible residuals."""
    refl = trace = signed = 0
    for t in (.2, .4, .7):
        rot = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
        v = np.eye(5)
        v[:2, :2] = rot
        # choose positive first eigenvector in each disjoint block
        v[2:4, 2:4] = np.array([[math.sin(t), -math.cos(t)], [math.cos(t), math.sin(t)]])
        w = np.array([1., .8, .9, .8, .1])
        def K(l):
            return (v*(w**l))@v.T
        assert K(1).min() >= -1e-12
        p = v[:, :4]@v[:, :4].T
        coef = np.linalg.solve(np.array([[z**j for j in range(1, 5)]
                                        for z in (1., .9, .8, .1)]), np.array([1., 1., 1., 0.]))
        poly = sum(c*K(j) for j, c in enumerate(coef, 1))
        close(p, poly)
        observable = np.diag([.2, .2, -.7, -.7, .9])
        for L in (1, 3, 7, 11):
            ff = observable @ K(L)
            for D in (1, 2, 4, 9):
                for z in (1., .9, .8):
                    jj = v[:, w == z]
                    lhs = np.trace(jj.T@ff@K(D)@ff.T@jj)
                    rhs = sum(g**D*np.linalg.norm(jj.T@ff@v[:, w == g])**2
                              for g in (1., .9, .8, .1))
                    close(lhs, rhs)
                    refl += 1
                full = np.trace(ff@K(D))/np.trace(K(L+D))
                near = ((w[:4]**(L+D))@np.diag(observable)[:4])/(w[:4]**(L+D)).sum()
                assert abs(full-near) <= 2*.1**(L+D)+1e-12
                trace += 1
            # Signed insertions need not commute with the transfer.
            table = np.array([np.diag(np.cos(np.arange(5)+z))@K(L)
                              @np.diag(np.sin(np.arange(5)-2*z)) for z in range(4)])
            for mask in product((-1., 1.), repeat=4):
                f = np.tensordot(mask, table, axes=1)
                lhs = np.linalg.norm(p@f@p)**2
                rhs = sum(coef[i-1]*coef[j-1]*np.trace(K(i)@f@K(j)@f.T)
                          for i, j in product(range(1, 5), repeat=2))
                close(lhs, rhs, 2e-8)
                a = v[:, :4].T@f@v[:, :4]
                close(lhs, np.sum(a*a))
                signed += 1
    return refl, trace, signed



def real_ratio():
    """AX82-83 at a true two-branch crossing of diagonal heat kernels."""
    n = 0
    for T in (16, 32, 64, 128, 256, 512):
        delta = 1/T**2
        eig = np.array([0., -T*math.log(2.)])
        # The excited multiplicity is 2**(4*T), giving equal heat weights at 4.
        p = np.array([.5, .5])
        score = eig-p@eig
        for factor in (.3, 1., 1.7, 2.2):
            w = factor*np.exp(delta*eig/2)
            d = 2*(w/(p@w)-1)/delta
            close(p@d, 0., 2e-10)
            assert math.sqrt(p@((d-score)**2)) < 1.
            rho = (p@w)/math.sqrt(p@(w*w))
            assert 1-rho <= T*T*delta**2
            n += 1
    return n


def structure():
    content = (HERE/'README.md').read_text()
    tags = [int(v) for v in re.findall(r'\\tag\{AX(\d+)\}', content)]
    assert tags == list(range(1, len(tags)+1)) and len(tags) == 83
    assert content.count(r'\[') == content.count(r'\]')
    assert content.count(r'\(') == content.count(r'\)')
    links = [v for v in re.findall(r'\]\(([^)]+\.md)\)', content) if '://' not in v]
    assert all((HERE/v).is_file() for v in links)
    return len(tags), len(set(links))


def check():
    x = physical_axes()
    q = exact_budgets()
    h = hidden_sum()
    grid = analytic_grid()
    menus = menu()
    assert x == (384, 336, 12)
    assert q == (1890, 1404)
    assert h[0] == 75
    print('x-closure, heat tilt, score', x)
    print('exact posterior, truncated columns', q)
    print('sum code masks and Gram cells', h)
    print('complex Gram entries', grid, 'thermal menu points', menus)
    assert real_ratio() == 24
    print("real half-circle normalizations", 24)
    cross, blocks = crossings(), signed_projections()
    assert cross == 144 and blocks == (144, 48, 192)
    print("branch laws, mirror sums, slit traces, polarized squares", cross, blocks)
    print('equation tags and linked texts', structure())


if __name__ == '__main__':
    assert sys.flags.optimize == 0
    assert sys.argv[1:] in ([], ['--lean'])
    if '--lean' in sys.argv:
        lean()
    check()

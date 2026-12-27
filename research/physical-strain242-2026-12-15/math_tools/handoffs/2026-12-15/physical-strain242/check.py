"""Offline checks of the STR finite estimates. No production sampling."""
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
    results = re.findall(r"'Strain242\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Strain242\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 43
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)








def close(x, y, err=2e-9):
    e = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
    if not e < err:
        raise AssertionError((e, np.asarray(x).shape))


def tablog(p, cols):
    """Log marginal lifted to the original binary cube."""
    n = (len(p) - 1).bit_length()
    cols = sorted(set(cols))
    y = p.reshape((2,) * n)
    d = y.sum(axis=tuple(i for i in range(n) if i not in cols), keepdims=True)
    return np.broadcast_to(np.log(d), y.shape).reshape(-1)


def ev(p, x):
    return float(p @ x)


def cost(p, a, b):
    return ev(p, np.log(p)-tablog(p, a)-tablog(p, b))


def condmi(p, a, b, c):
    return (tablog(p, a+b+c)+tablog(p, c)
            - tablog(p, a+c)-tablog(p, b+c))


def dtc(p, groups, cond):
    v = sum(groups, [])
    h = tablog(p, cond)+(len(groups)-1)*tablog(p, cond+v)
    return h - sum(tablog(p, cond+list(set(v)-set(g))) for g in groups)


def strain_case(q, rng):
    # Binary bases, paired ends and a private variable per gap.
    f, l, r, c = [list(range(q*i, q*(i+1))) for i in range(4)]
    d = [[f[i], l[i], r[i]] for i in range(q)]
    w = [[r[i-1], l[i]] for i in range(q)]
    n = 4*q
    rows = np.indices((2,)*n, dtype=np.int8).reshape(n, -1)
    def idx(cols):
        return sum(rows[j].astype(np.int32) << i for i, j in enumerate(cols))
    def unit(k):
        x = rng.exponential(1., k) + .014
        return x / x.sum()
    qd = np.prod([unit(8)[idx(di)] for di in d], axis=0)
    pay = np.exp(.6 * rng.standard_normal(1 << (3*q)))[idx(f+l+r)]
    J = math.log(pay.max()/(pay@qd/2**q))
    pd = qd*pay
    p = pd.copy()
    for j in range(q):
        z = rng.uniform(.02, .98, 1 << (q+2))[idx(f+w[j])]
        p *= np.where(rows[c[j]], z, 1-z)
    p /= p.sum()
    a = dtc(p, [[j] for j in c], f)
    iscores = [condmi(p, [l[j]], [r[j]], [f[j]]) for j in range(q)]
    u = sum(iscores)
    assert ev(p, np.exp((a-u-(q-1)*J)/(3*q-1))) <= 1+2e-10
    s = p*np.exp(rng.normal(size=len(p)))
    s /= s.sum()
    kl = ev(s, np.log(s/p))
    C = ev(s, dtc(s, [[j] for j in c], f))
    D = ev(s, dtc(s, [w[i]+[c[i]] for i in range(q)], f))
    dw = ev(s, dtc(s, w, f))
    b = kl - ev(s, tablog(s, f+l+r)-tablog(p, f+l+r))
    pd0 = tablog(s, f+l+r)
    v = ev(s, pd0-sum(tablog(s, di) for di in d))
    m = sum(ev(s, condmi(s, [l[i]], [r[i]], [f[i]])) for i in range(q))
    sd = sum(tablog(s, di)-tablog(s, [di[0]]) for di in d)
    switch = sum(tablog(s, di)*2 - tablog(s, di[:2])
                 - tablog(s, di[::2]) for di in d)
    mi = sum(condmi(s, [l[i]], [r[i]], [f[i]]) for i in range(q))
    close(switch-sd, mi)
    eps = 1e-9
    assert ev(s, a) <= C+kl+eps and C <= D+eps and D <= dw+(q-1)*b+eps
    assert dw <= m+(q-1)*v+eps and v <= kl-b+J+eps
    assert ev(s, a-u) <= 2*q*kl+(q-1)*J+eps


def arc_case(n, mask, rng):
    # Three bits per row, two private wall bits per selected strip.
    # A Gram factor for each fixed wall pair gives a positive real transfer.
    a = [i for i in range(n) if mask & (1<<i)]
    m = len(a)
    f, g, h = [list(range(n*j, n*(j+1))) for j in range(3)]
    x = list(range(3*n, 3*n+m))
    y = list(range(3*n+m, 3*n+2*m))
    row = f+g+h
    nv = 3*n+2*m
    bit = np.indices((2,)*nv, dtype=np.int8).reshape(nv, -1)
    # One or both extra horizontal bottoms can be omitted at isolated nodes.
    deg = [.5*((i in a)+((i-1) % n in a)) for i in range(n)]
    keep = [i for i in f if deg[i] or rng.random() > .5]
    G = g+list(set(f)-set(keep))
    def code(i):
        return 4*bit[f[i]]+2*bit[g[i]]+bit[h[i]]
    uv = np.array(list(product(range(2), repeat=3)))
    ff, gg, hh = uv.T
    feat = rng.lognormal(0, .47, (4, 2, 2))
    left, right = rng.lognormal(0, .6, (2, 2, 2))
    W = np.zeros((8, 8, 2, 2))
    for l, r in product(range(2), repeat=2):
        M = (feat[2*l+r, ff] * (left[gg, l]*right[hh, r])[:, None])
        W[:, :, l, r] = M @ M.T
    S = W.sum(axis=(2, 3))
    W /= np.linalg.eigvalsh(S)[-1]
    S = W.sum(axis=(2, 3))
    K = np.linalg.matrix_power(S, n).trace()
    pi = np.diag(np.linalg.matrix_power(S, n))/K
    lw = np.zeros(bit.shape[1])
    selected = lw.copy()
    logF = lw.copy()
    lp = lw.copy() - math.log(K)
    for i in range(n):
        b, c = code(i), code((i+1) % n)
        s = np.log(S[b, c])
        if i in a:
            j = a.index(i)
            z = np.log(W[b, c, bit[x[j]], bit[y[j]]])
            lp += z
            lw += z
            selected += s
            logF += s-.5*np.log(pi[b]*pi[c])
        else:
            lp += s
    p = np.exp(lp)
    close(p.sum(), 1)
    close(tablog(p, row), lp+selected-lw)
    sr = rng.normal(0, .7, len(p))
    st = p*np.exp(sr)
    st /= st.sum()
    lq = np.log(st)
    akl = ev(st, lq-lp)
    bkl = ev(st, lq-tablog(st, row)-lw+selected)
    def recon(out, u, v, j, k):
        return (tablog(st, out)+tablog(st, u+j)-tablog(st, j)
                +tablog(st, v+k)-tablog(st, k))
    lr = recon(keep+x+y, G, h, keep+x, keep+y)
    lv = recon(row, x, y, keep+G, keep+h)
    R = np.exp(lr)
    close(R.sum(), 1)
    close(np.exp(lv).sum(), 1)
    close(ev(st-R, lw), 0)
    close(ev(st-R, lr), 0)
    def timeinfo(cols):
        return ev(st, tablog(st, cols)-sum(tablog(st, [j for j in cols if j % n == i])
                                             for i in range(n)))
    jfg, jfh, jf = map(timeinfo, (keep+G, keep+h, keep))
    def T(q, i):
        cols = lambda z: [j for j in z if j % n == i]
        return ev(q, condmi(q, cols(G), cols(h), cols(keep)))
    ts, tr = (np.array([T(q, i) for i in range(n)]) for q in (st, R))
    def discrepancy(q):
        u = np.log(q)-lw+(m == n)*math.log(K)
        for i in range(n):
            u -= (1-deg[i])*tablog(q, [i, n+i, 2*n+i])
        z = ev(q, u)
        assert z >= -1e-9 and ev(q, np.exp(-u)) <= 1+1e-9
        return z
    cs, cr = discrepancy(st), discrepancy(R)
    d = np.array([ev(st, tablog(st, [i, n+i, 2*n+i])-np.log(pi[code(i)]))
                  for i in range(n)])
    close(cs-cr, ev(st, lq-lr) - (1-np.array(deg))@(ts-tr))
    term = ev(st, logF)-(m==n)*math.log(K)-bkl-deg@d
    close(timeinfo(row)-cs, term)
    assert bkl+deg@d <= m*akl+1e-9
    wall = ev(st, condmi(st, x, y, keep))
    close(wall, term-jfg-jfh+jf+deg@ts+(1-np.array(deg))@tr+ev(st, lq-lv)+cr)
    def dk(cols):
        return ev(st, tablog(st, cols)-sum(tablog(p, [j for j in cols if j % n == i])
                                          for i in range(n)))
    tt = 0.
    for i, a_i in enumerate(deg):
        if a_i:
            tt += a_i*ev(st, condmi(p, [n+i], [2*n+i], [i]))
    assert deg@(ts-d)-jfg-jfh+jf >= tt-dk(keep+G)-dk(keep+h)-2e-9
    if m >= 2:
        close(ev(p, np.exp(condmi(p, x[1:], y[1:], keep)
                           -condmi(p, x, y, keep))), 1.)

def mm(A, B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def exact_return():
    # Choose n=2 first, as unequal row lengths exercise sqrt(pi).
    tests = 0
    for a,b,c in product(range(1, 7), repeat=3):
        if a*c <= b*b:
            continue
        M = [[F(a), F(b)], [F(b), F(c)]]
        # A row-sum upper bound suffices to get contraction.
        d = max(a+b, b+c)
        S = [[v/d for v in row] for row in M]
        A = [[[F(1), F(0)], [F(0), F(1)]]]
        for _ in range(7):
            A.append(mm(A[-1], S))
        for n in range(2, 8):
            K = sum(A[n][i][i] for i in range(2))
            pi = [A[n][i][i]/K for i in range(2)]
            for h in range(1, n):
                # Both sides of STR43 in Q[sqrt(pi_0 pi_1)].
                mass = v = z = w = u = F(0)
                for i,j in product(range(2), repeat=2):
                    p = A[h][i][j]*A[n-h][j][i]/K
                    mass += p
                    t = K*p/A[h][i][j]
                    if i == j:
                        v += t*pi[i]
                        w += A[n-h][j][i]*pi[i]
                    else:
                        z += t
                        u += A[n-h][j][i]
                assert mass == 1 and v == w and z == u
                assert v <= 1 and z*z*pi[0]*pi[1] <= (1-v)**2
                tests += 1
    return tests


def change(rng):
    n = 3
    bits = list(product((0,1), repeat=n))
    ix = [[tuple(row[j] for j in cols) for row in bits]
          for cols in ((0,), (0,1), (0,2), (0,1,2))]
    def projected(p, labels):
        h = {}
        for a, x in zip(labels, p):
            h[a] = h.get(a, 0) + x
        return [h[a] for a in labels]
    tests = 0
    for _ in range(120):
        p,q = ([int(x) for x in rng.integers(1, 501, len(bits))]
               for _ in range(2))
        p,q = ([F(x, sum(u)) for x in u] for u in (p,q))
        C = F(int(rng.integers(1, 5)))
        lam = [min(x, C*y) for x, y in zip(p,q)]
        pl = [projected(p, k) for k in ix]
        ql = [projected(q, k) for k in ix]
        for t in (2, 3, 7, 11, 23):
            low = F(0)
            for i in range(len(bits)):
                x,y = ([u[i] for u in tab] for tab in (pl,ql))
                f = lambda u: u[0]*u[3]/(u[1]*u[2])
                if t**4*f(x) < f(y):
                    low += lam[i]
                    assert min(t*x[0]-y[0],t*x[3]-y[3],t*y[1]-x[1],t*y[2]-x[2]) < 0
                tests += 1
            assert t*low <= 2*(1+C)
    return tests


def choices():
    tests = 0
    for n in range(2, 10):
        for mask in range(1, 1 << n):
            degree = [((mask>>i)&1)+((mask>>((i-1)%n))&1) for i in range(n)]
            v = sum(x > 0 for x in degree)
            p = mask.bit_count()
            assert sum(degree) == 2*p and p <= v <= 2*p
            assert p-int(n == p) >= 1
            tests += 1
    for n in range(1, 7):
        pairs = list(product(range(1 << n), repeat=2))
        summed = sum((a & b).bit_count() for a,b in pairs)
        assert n*summed == sum(a.bit_count() for a in range(1 << n))**2
        tests += len(pairs)
    for n in range(1, 10):
        for p in range(1,n+1):
            # XOR and replicated XOR for the same visible row width.
            assert 2**(p*n) >= 2**n
            if p>1:
                assert 2**(p*n) > 2**n
    # Direct three-share uniform parity mask for each private bit.
    for side in range(3):
        seen = {}
        for a,b,x,y in product((0,1),repeat=4):
            z = (x,y,a^b^x^y)
            s = z[:side]+z[side+1:]
            seen.setdefault(s, set()).add((a,b))
            assert a^b == z[0]^z[1]^z[2]
        assert all(len(v)==4 for v in seen.values())
    return tests


if __name__ == '__main__':
    assert set(sys.argv[1:]) <= {'--lean'}
    rng = np.random.default_rng(242)
    count = 0
    for q, times in ((2,90),(3,38),(4,4)):
        for _ in range(times):
            strain_case(q,rng)
            count += 1
    panels = 0
    for n, rep in ((2,8),(3,5),(4,1)):
        for mask in range(1, 1 << n):
            for _ in range(rep):
                arc_case(n, mask, rng)
                panels += 1
    print('mixed-wall grouping', count, 'paths/cycles', panels)
    print('STR43 rational', exact_return(), 'changes', change(rng), 'choices', choices())
    if '--lean' in sys.argv:
        lean()
    print('STR finite tests passed')

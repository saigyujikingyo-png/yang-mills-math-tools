"""Independent deterministic finite checks for SM. No Wilson sampling."""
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
    results = re.findall(r"'Seams211\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Seams211\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 38
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def t_chain():
    # t-cycle. Binary inner layers, two binary coordinates on each long wall.
    size = 16
    states = [4 if j in (0, 8) else 2 for j in range(size)]
    total = math.prod(states)
    a = np.array(np.unravel_index(np.arange(total), states), dtype=np.int16)
    # Multiple nonstationary strictly positive t-circles, both arms identical.
    rng = np.random.default_rng(2026211)
    w, g = [i//2 for i in (a[0], a[8])], [i%2 for i in (a[0], a[8])]
    Ws = [w[0], w[1]]
    Gs = [g[0], g[1]]
    for rep in range(4):
        p = np.ones(total)
        for k in range(8):
            m = rng.integers(1, 10, size=(states[k], states[k+1]))
            p *= m[a[k], a[k+1]]*m[a[-k], a[-k-1]]
        p /= p.sum()

        def lp(L):
            idx = np.zeros(total, dtype=np.int32)
            for j in L:
                idx = idx*(int(j.max())+1)+j
            return np.log(np.bincount(idx, weights=p)[idx])

        def info(x, y, z):
            return lp(x+y+z)+lp(z)-lp(x+z)-lp(y+z)

        A, D = [a[1], a[2], a[4], a[6], a[7]], [a[3], a[5]]
        Ar, Dr = [a[-1], a[-2], a[-4], a[-6], a[-7]], [a[-3], a[-5]]
        # This C has a different time footprint, identities need no x-Markov input.
        C = D+Dr
        wall = A+Ar
        W = Ws+Gs
        l0 = info(wall, C, Ws)
        l1 = info(wall, C, W)
        close(l1, info(A, D, W)+info(Ar, Dr, W))
        close(l0-l1, info(Gs, wall, Ws)-info(Gs, wall, Ws+C))
        close(info(Gs, wall, Ws),
              info(Gs, A, Ws)+info(Gs, Ar, Ws)-info(A, Ar, Ws))
        for s, y in [(1, A), (-1, Ar)]:
            j = [[a[s], a[2*s]], [a[6*s], a[7*s]]]
            b = [[a[s*3]], [a[s*5]]]
            B = b[0]+b[1]
            close(info(Gs, y, Ws), info(Gs, B, Ws)+info(Gs, y, Ws+B)
                  - info(Gs, B, Ws+y))
            h = lp(j[0]+j[1]+Ws+B)-lp(Ws+B)
            zz = 0.
            for i in (0, 1):
                vi, xi = [w[i]], [g[i]]
                h -= lp(j[i]+vi+b[i])-lp(vi+b[i])
                z = info(xi, j[i], vi+b[i])
                zz += z
                r = [a[s*(2+4*i)]]
                pre = [a[s*(1+6*i)]]
                close(z, info(xi, pre, vi+r)+info(xi, r, vi+b[i]) -
                      info(xi, r, vi+b[i]+j[i])-info(pre, b[i], vi+r))
                close(z-info(xi, j[i], vi),
                      info(xi, b[i], vi+j[i])-info(xi, b[i], vi))
                close(p@np.exp(-z), 1)
            close(p@np.exp(-h), 1)
            close(info(Gs, y, Ws+B), zz-h)
    print('SM7,8,27,28 four exact-law time chains', total, 'configurations each')


def pair_swap(M):
    # Direct, single exchange, midpoint. Rows/columns use ordered pairs.
    n, k = M.shape
    D = np.kron(M, M)
    E = D.reshape(n, n, k, k).swapaxes(2, 3).reshape(n*n, k*k)
    return D, E, np.sqrt(D*E)


def segment_sim():
    rng = np.random.default_rng(21145)
    num = 0
    for d, e, g, k in [(2, 2, 2, 2), (3, 4, 2, 5), (6, 3, 4, 2)]:
        for _ in range(47):
            L, M, R = [rng.integers(1, 20, size=sh).astype(float)
                       for sh in ((d, e), (e, g), (g, k))]
            D, E, G = pair_swap(L@M@R)
            dl, el, gl = pair_swap(L)
            dm, em, gm = pair_swap(M)
            dr, er, gr = pair_swap(R)
            close(D, dl@dm@dr)
            close(E, dl@em@dr)
            close(E, el@em@er)
            close(D, el@em@dr)
            assert np.all(dl@gm@dr <= G+1.e-12*D)
            assert np.all(gl@gm@gr <= G+1.e-12*D)
            assert np.all(dl@np.minimum(dm, em)@dr <= np.minimum(D, E)+1.e-12*D)
            num += 1
    print('SM13 segment interpolation, lengths 3, non-square positive matrices', num)


def x_ring():
    # True binary transfer on 4 time rows. Q is the other arm.
    # At fixed W=(time rows 0 and 2), compute transfer of rows 1 and 3.
    bits = list(product(range(2), repeat=2))
    S = np.zeros((16, 16))
    R = np.eye(16).reshape(16,4,2,2).swapaxes(2,3).reshape(16,16)
    H = np.zeros((16, 16))
    q = np.zeros((16, 16))
    T = 6
    def strip(i, j):
        u, v = bits[i]
        u1, v1 = bits[j]
        M = np.array([[2.**((u == a)+(v == a)+(a == b)) for b in (0,1)]
                      for a in (0,1)])
        return M, 2.**((u == u1)+(v == v1))

    for i, j in product(range(4), repeat=2):
        M, c = strip(i, j)
        D, E, G = pair_swap(M)
        inds = (slice(4*i,4*i+4), slice(4*j,4*j+4))
        S[inds] = c*D
        H[inds] = c*G
        q[inds] = (D <= E)*c*D
    close(S@R, R@S)
    close(R@H, H)
    close(H@R, H)
    close(S@R, 2*((S+S@R)/2)-S)
    assert np.all(H <= (S+S@R)/2+1.e-12)
    P = np.linalg.matrix_power
    Z = np.trace(P(S,T))
    theta = np.trace(R@P(S,T))/Z
    assert 0 < theta <= 1
    prob = np.trace(q@P(S,T-1))/Z
    assert prob**2 <= np.trace(P(q@P(S,T//2-1),2))/Z+1.e-13
    num = np.zeros(4)
    # Integrate W explicitly. All 2^T masks are checked below.
    for base in product(range(4), repeat=T):
        W = 1.
        b = np.eye(2)
        h = np.eye(4)
        rev = np.eye(4)
        for i in range(T):
            m, c = strip(base[i], base[(i+1)%T])
            b = b@m
            d, e, g = pair_swap(m)
            W *= c
            h = h@(g if i == 0 else d)
            rev = rev@(e if i%2==1 else d)
        num += W*np.array([np.trace(b)**2, np.trace(b@b), np.trace(h), np.trace(rev)])
    close(num/Z, [1., theta, np.trace(H@P(S,T-1))/Z, theta])
    for mask in product(range(2), repeat=T):
        a = np.eye(16)
        for i in mask:
            a = a@(S@R if i else S)
        close(np.trace(a)/Z, theta if sum(mask)%2 else 1.)
    print('SM14,17-21 x-circle, W tables',4**T,'parities',2**T,
          'theta H q', *(format(x, '.12f') for x in (theta,num[2]/Z,prob)))


def guards():
    M, R = np.array([[1,4],[4,1]]), np.array([[4,1],[1,4]])
    assert F(int(np.trace((M@R)@(M@R))), int(np.trace(M@R))**2) == F(706,256)
    # Rank-one return at one common W versus W resampled twice.
    for n in (8, 20, 40, 80, 160, 256):
        M = np.eye(n)+1./n**3
        z = np.ones(n)/n**4
        z[0] += 1
        joint = M*np.outer(z,z)
        success = joint[0,0]/joint.sum()
        assert success**2 >= 1-1/n**4
        prob = (1-1/n)*(np.trace(M)/M.sum())**2
        assert prob > 1-2/n and (1/(1+n**3))**2 <= n**(-6)
        H = np.sqrt(M)
        H /= np.linalg.norm(H)
        assert ((H.T@H)**2).sum() <= 2/n
    for k in range(10001):
        p = k/10000
        t = 3-math.sqrt(9-p)
        assert abs(t*(6-t)-p) < 1.e-13
    print('SM16 roots 10001, common and resampled counterexamples 6, odd ratio 353/128')


if __name__ == '__main__':
    if '--lean' in sys.argv:
        lean()
    t_chain()
    segment_sim()
    x_ring()
    guards()

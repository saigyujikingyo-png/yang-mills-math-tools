"""Deterministic finite checks for ES. No Wilson ensembles are generated."""
from fractions import Fraction as Q
from itertools import product, permutations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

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
    results = re.findall(r"'Seam205\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Seam205\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', src.read_text(), flags=re.MULTILINE))
    assert len(results) == 28
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('ES Lean declarations', len(results))


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)



def exact_checks():
    count = 0
    for i, j, k, l in product(range(1, 8), repeat=4):
        a, b, c, d = (Q(t, t+1) for t in (i, j, k, l))
        assert (a*b)*(c*d) == (a*d)*(c*b)
        assert 4*(a*b)*(c*d) <= (a*d+c*b)**2
        assert a <= min(b, c)+abs(a-b)+abs(a-c)
        assert (a*b+c*d)**2 <= (a*a+c*c)*(b*b+d*d)
        assert (a*b+c*d)**2 + (a*d-c*b)**2 == (a*a+c*c)*(b*b+d*d)
        n = i-1
        assert n <= 1+n*(n-1)//2
        cost, linear = a, c
        T = i*(b+d)
        assert i*d*(linear+cost)+i*b*linear-T*(linear+cost) == -i*b*cost
        count += 1
    print('ES rational cross, hit and exponent checks', count)


def bits(n):
    return np.array(list(product((0, 1), repeat=n)), dtype=np.int32)


def pack(z):
    return z @ (1 << np.arange(z.shape[-1]-1, -1, -1))


def transfer(t, xw, tw):
    # Counting basis, x is the propagation direction. Each vertical bond has half weight.
    r = bits(t)
    v = np.sqrt(np.prod(tw[r, np.roll(r, -1, axis=1)], axis=1))
    e = np.prod(xw[r[:, None], r[None, :]], axis=2)
    m = v[:, None]*e*v[None, :]
    assert np.min(np.linalg.eigvalsh(m)) > -2e-11
    return m


def cycles(p):
    unseen = set(range(len(p)))
    groups = []
    while unseen:
        j = min(unseen)
        group = []
        while j in unseen:
            unseen.remove(j)
            group.append(j)
            j = p[j]
        groups.append(group)
    return groups


def wall_matrix(bits_e, plus, minus, col, i):
    # Build one physical t wall with the frame at the V endpoint included once.
    a = np.empty((len(plus), len(minus), 2+plus.shape[-1]+minus.shape[-1]),
                 dtype=np.int32)
    c = plus.shape[-1]+1
    a[:, :, 0], a[:, :, c] = bits_e[i, col]
    a[:, :, 1:c] = plus[:, None, i, col, :]
    a[:, :, c+1:] = minus[None, :, i, col, :]
    return pack(a)


def strip_lookup(h, xw, tw):
    # Direct sum over all interior spins of a time arm on a segment of x length two.
    n = h-1
    w = bits(n)
    tick = bits(6+2*n)
    ans = np.zeros(len(tick))
    grid = np.empty((len(tick), 3, h+1), dtype=np.int32)
    grid[:, :, 0] = tick[:, :3]
    grid[:, :, h] = tick[:, 3:6]
    grid[:, 0, 1:h] = tick[:, 6:6+n]
    grid[:, 2, 1:h] = tick[:, 6+n:]
    for row in w:
        grid[:, 1, 1:h] = row
        v = tw[grid[:, :, :-1], grid[:, :, 1:]]
        a = xw[grid[:, :-1, :], grid[:, 1:, :]]
        ans += (np.sqrt(v[:, 0].prod(1)*v[:, 2].prod(1))*v[:, 1].prod(1)
                * np.sqrt(a[:, :, 0].prod(1)*a[:, :, h].prod(1))
                * a[:, :, 1:h].prod((1, 2)))
    return ans


def arms(e, mid, wall, lookup, lower=False):
    u = np.empty((len(mid), 2, 3, 2), dtype=np.int32)
    u[:, :, 0] = e[None, :, 0]
    u[:, :, 2] = e[None, :, 1]
    u[:, :, 1] = mid
    if lower:
        u = u[:, :, :, ::-1]
    ans = 1.
    for i in range(2):
        bases = np.concatenate([u[:, i, :, 0], u[:, i, :, 1]], axis=1)
        off = wall[:, i].reshape((len(wall), -1))
        idx = pack(bases)[:, None]*(2**off.shape[1])+pack(off)[None, :]
        ans = ans * lookup[idx]
    return ans


def spin_cut(t, d, g, xw, tw):
    # Independent contraction along x, t, and the short rectangles at both ends.
    q, b = 2, 2
    n = q*(b+g)
    x = transfer(t, xw, tw)
    z = np.trace(np.linalg.matrix_power(x, n))
    close(z, np.trace(np.linalg.matrix_power(transfer(n, tw, xw), t)))
    big = np.linalg.matrix_power(transfer(2*t, xw, tw), b)
    gap = np.linalg.matrix_power(x, g)
    norm3 = np.trace(gap@gap)*np.linalg.norm(big, 'fro')
    norm4 = np.linalg.eigvalsh(x)[-1]**(q*g)*np.trace(big)
    corners = bits(8).reshape((-1, 2, 2, 2))
    mid = bits(4).reshape((-1, 2, 2))
    wp = bits(4*(d-1)).reshape((2**(4*(d-1)), 2, 2, d-1))
    wm = bits(4*(t-d-1)).reshape((2**(4*(t-d-1)), 2, 2, t-d-1))
    lu, ld = strip_lookup(d, xw, tw), strip_lookup(t-d, xw, tw)
    # Marginalizing the positive-time wall before taking roots is part of ES2.
    prob = []
    cross_sum = 0.
    nt = 0
    for e in corners:
        left = [wall_matrix(e, wp, wm, 0, i) for i in range(2)]
        right = [wall_matrix(e, wp, wm, 1, i) for i in range(2)]
        F = gap[right[0], left[1]]*gap[right[1], left[0]]
        up = arms(e, mid, wp, lu)
        dn = arms(e, mid, wm, ld, True)
        M = up@F
        prob.append((M*dn)/z)
        er = e.copy()
        er[:, :, 1] = e[::-1, :, 1]
        mid_r = mid.copy()
        mid_r[:, :, 1] = mid[:, ::-1, 1]
        flipped = arms(er, mid_r, wm, ld, True)
        G = up.T@flipped
        # U0 -> V0 -> U1 -> V1 -> U0, with all original time and space weights.
        indices = []
        for side in (0, 1):
            xlist = []
            for i in range(q):
                xlist.append(np.full((len(wp), len(wm), 1), e[i, side, 0]))
                xlist.append(np.broadcast_to(wp[:, None, i, side], (*F.shape, d-1)))
                xlist.append(np.full((len(wp), len(wm), 1), e[i, side, 1]))
                xlist.append(np.broadcast_to(wm[None, :, 1-i, side], (*F.shape, t-d-1)))
            indices.append(pack(np.concatenate(xlist, axis=2)))
        close(G, big[indices[0], indices[1]])
        cross_sum += np.sum(G*G)
        if t-d == 2:
            m = len(wm)
            # Identity, two-end permutation, and a coupled rank-one matching.
            split = np.eye(m)[np.arange(m) ^ 5]
            v = np.arange(1, m+1, dtype=float) + e.sum()
            v /= np.linalg.norm(v)
            C = np.outer(v, v[::-1])
            for op in (np.eye(m), split, C):
                close(np.sum((F@op)*G), np.sum((M@op)*flipped))
                assert np.linalg.norm(F@op) <= np.linalg.norm(F)+1e-8
                nt += 1
        else:
            nt += 1
    close(cross_sum, np.sum(big*big))
    prob = np.asarray(prob)
    close(prob.sum(), 1.)
    er = corners.copy()
    er[:, :, :, 1] = corners[:, ::-1, :, 1]
    ei = pack(er.reshape((len(er), -1)))
    mid_r = mid.copy()
    mid_r[:, :, 1] = mid[:, ::-1, 1]
    yi = pack(mid_r.reshape((len(mid), -1)))
    pr = prob[ei[:, None], yi[None, :]]
    h = np.sqrt(prob*pr).sum()
    assert z*h <= min(norm3, norm4)*(1+2e-11)
    # Explicit E,R-dependent rank-one matching on caps. R is left unchanged.
    rv = pack(wm[:, :, :, 1:].reshape((len(wm), -1)))
    mass = 0.
    h0 = 0.
    information = 0.
    reference_mass = 0.
    for k in np.unique(rv):
        p = prob[:, :, rv == k]
        u = pr[:, :, rv == k]
        p0, u0 = p.sum(-1), u.sum(-1)
        ref = np.sqrt(p.sum(axis=1)/p0.sum(axis=1, keepdims=True))
        rev = np.sqrt(u.sum(axis=1)/u0.sum(axis=1, keepdims=True))
        hit = np.einsum('eyv,ev->ey', np.sqrt(p), ref)
        hit2 = np.einsum('eyv,ev->ey', np.sqrt(u), rev)
        mass += np.sum(hit*hit2)
        reference_mass += np.minimum(p0, u0).sum()
        information += np.sum(p*np.log(p/(p0[..., None]*ref[:, None, :]**2)))
        a, a2 = hit/np.sqrt(p0), hit2/np.sqrt(u0)
        close(np.sum(hit*hit2), np.sum(np.sqrt(p0*u0)*a*a2))
        h0 += np.sqrt(p0*u0).sum()
    assert z*mass <= norm3*(1+2e-11)
    # Symmetric min-density comparison and Jensen in ES20a.
    assert information+1e-11 >= -reference_mass*math.log(mass/reference_mass)
    assert max(h, mass) <= h0+2e-11
    print(f'ES positive spin cut t={t} d={d} g={g} direct contractions {nt}, '
          f'raw affinity {h:.8f}, endpoint matching {mass:.8f}, erased {h0:.8f}')


def crossing():
    w = np.array([[1.20, .47], [.47, 1.1]])
    v = np.array([[1.15, .59], [.59, 1.07]])
    for t, d, g in ((4, 2, 1), (4, 1, 1), (3, 1, 2)):
        spin_cut(t, d, g, w, v)
    # No deletion. The residual seam is an actual permutation, not the identity.
    ncheck = 0
    changed = False
    for q, u, t in ((2, 2, 2), (3, 1, 2), (3, 2, 3), (4, 2, 2)):
        n = q*u
        v0 = bits(n)
        xt = np.linalg.matrix_power(transfer(n, v, w), t)
        for off in range(1, q):
            if math.gcd(off, q) != 1:
                continue
            xx = np.linalg.matrix_power(transfer(t*q, w, v), u)
            ind_t = pack(np.roll(v0, u*off, axis=1))
            ind_x = pack(np.roll(bits(t*q), t*pow(off, -1, q), axis=1))
            a = xt[np.arange(len(xt)), ind_t].sum()
            b = xx[np.arange(len(xx)), ind_x].sum()
            close(a, b)
            assert a <= min(np.trace(xt), np.trace(xx))+1e-9
            changed |= np.trace(xx)-b > .01
            ncheck += 1
    assert changed
    print('ES shifted positive t/x seam equalities', ncheck)


def multiple_arms():
    # Three segments. The uncovered kernel carries the cyclic relabelling,
    # including when the reported permutation itself is not cyclic.
    xw = np.array([[1.15, .60], [.60, 1.1]])
    tw = np.array([[1.30, .50], [.50, 1.05]])
    q, t, b, g = 3, 2, 1, 1
    cut = transfer(t, xw, tw)
    n = q*(g+b)
    group = bits(q*t).reshape(-1, q, 2)
    codes = pack(group)
    F = np.prod(cut[codes[None, :, :], np.roll(codes[:, None, :], -1, axis=2)], axis=2)
    z = np.trace(np.linalg.matrix_power(cut, n))
    close((F*F).sum(), np.trace(cut@cut)**q)
    count = 0
    for perm in permutations(range(q)):
        a = group[:, :, 0]
        c = group[:, :, 1]
        def arm(v):
            f = np.sqrt(np.prod(tw[a, v], axis=1))
            path = np.sqrt(np.prod(xw[a[:, None], a[None, :]]*
                                   xw[v[:, None], v[None, :]], axis=2))
            return f[:, None]*path*f[None, :]
        direct = arm(c)
        shifted = arm(c[:, perm])
        cross = direct*shifted
        bound = 1.
        expected = 1.
        for cycle in cycles(perm):
            cutlong = transfer(t*len(cycle), xw, tw)
            bound *= np.trace(cutlong@cutlong)
            expected *= np.trace(cutlong)
        close(np.sum(cross**2), bound)
        close(np.trace(cross), expected)
        assert (F*cross).sum() <= np.linalg.eigvalsh(cut)[-1]**q*expected+1e-9
        if perm == (0, 1, 2):
            close((F*cross).sum(), z)
        count += 1
    print('ES three-segment permutations with matched x spectra', count)


def combinatorics():
    total = 0
    for q in range(2, 9):
        count = np.zeros(q+1, dtype=np.int64)
        for p in permutations(range(q)):
            l = cycles(p)
            assert sum(map(len, l)) == q
            count[len(l)] += 1
            total += 1
        assert sum(int(j)*q**i for i, j in enumerate(count)) == (
            math.comb(2*q-1, q)*math.factorial(q))
        for k in range(1, q+1):
            assert int(sum(count[k:]))*q**k <= 4**q*math.factorial(q)
    print('ES cycle tables', total)
    # A tiny code and exact posterior score. The first coordinate is an endpoint.
    m = 8
    for e in (0, 1):
        p = np.full((m, m), Q(1, m*m*13), dtype=object)
        for i in range(m):
            p[i, (i+e) % m] += Q(12, 13*m)
        assert sum(p.ravel()) == 1
        f = np.array(p, dtype=float)
        ref = f.sum(0)
        affin = np.sum(np.sqrt(m*f*ref), axis=1)
        for i in range(1, m):
            u = np.roll(f, i, axis=0)
            correct = np.sum(np.maximum(f, u))/2
            assert 1-correct <= np.sqrt(f*u).sum()/2+1e-12
            for h in (.1, .25, .5, .75, 1.):
                low, hit = m*f <= ref/h**2, affin >= h
                assert np.all((m*f*low).sum(1) <= affin/h+1e-12)
                b = np.roll(affin, i)
                assert np.mean(hit & (b >= h))*h*h <= np.mean(affin*b)+1e-12
    print('ES finite posteriors and hit comparisons', 2*(m-1)*5)


def reverse_checks():
    # Given the complete latent marker, every branch is exactly private.
    panels = 0
    for n in range(3, 8):
        table = bits(n)
        for a in range(1, n):
            rule = (table[:, 0]+a-1) % (n-1)+1
            out = np.array(table)
            out[np.arange(len(out)), rule] = -1
            good = {}
            for row, parity in zip(out, table.sum(1) % 2):
                good.setdefault(tuple(row), [0, 0])[parity] += 1
            assert all(x == y for x, y in good.values())
            panels += len(good)
        for s in range(1, n+1):
            assert Q(s, n)**2 <= Q(s, n)
    print('ES adaptive parity leaves', panels)
    # A fair bit and an encrypted copy of it can be marginally independent.
    for x, y in product(range(2), repeat=2):
        assert (x ^ (x ^ y)) == y
        assert sum((z ^ y) == x for z in range(2)) == 1
    # An internally shared wall cannot be matched by an arbitrary L2 contraction.
    c = np.zeros((4, 4))
    c[:, 0] = .5
    close(np.linalg.norm(c, 2), 1.)
    assert c[:, 0].sum() == 2.
    # Non-positive one-step involution with nonnegative entries.
    flip = np.array([[0., 1.], [1., 0.]])
    assert np.trace(flip) == 0. and np.linalg.norm(flip, 'nuc') == 2.
    # Cutoff tests with fixed long edge and then fixed transverse edge.
    for h in (2.**-12, 2.**-14, 2.**-18):
        for x in (1, 8, 64, 256):
            close(2/h*math.asinh(math.sin(math.pi*h/x)), 2*math.pi/x, 2e-6)
        assert 4*math.sin(math.pi*h)**2*math.log(1/h) < .001
        assert 1/(h*h*math.log(1/h)) > 100
    close(8*math.sin(math.pi/4)**2, 4.)
    print('ES red-team controls passed')


def main():
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    exact_checks()
    crossing()
    multiple_arms()
    combinatorics()
    reverse_checks()
    if '--lean' in sys.argv:
        lean()
    print('ES checks passed')


if __name__ == '__main__':
    main()

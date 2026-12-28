"""Reproducible finite checks for SLV. No production chain or network."""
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
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Sliver252\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Sliver252\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(names) == len(set(names)) == 58
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('SLV Lean declarations', len(names))


def check_parity():
    rng = np.random.default_rng(25201)
    cases = states = misses = 0
    near = F()
    for m in range(1, 8):
        inputs = [[F(1)-F(1, 2**32)]*m, [F(0)]*m, [F(1, 2)]*m]
        inputs += [[F(int(x), 32) for x in rng.integers(0, 32, size=m)]
                   for _ in range(30)]
        for u in inputs:
            z = {r: F() for r in (-1, 1)}
            w = z.copy()
            for e in product((-1, 1), repeat=m):
                r = math.prod(e)
                a = math.prod(1+x*y for x, y in zip(u, e))
                z[r] += a
                w[r] += a*sum(1-x*y for x, y in zip(u, e))
                states += 1
            q = math.prod(u)
            b = sum(1-x*x for x in u)
            assert q*b <= 2*(1-q)
            for r in (-1, 1):
                assert z[r] == 2**(m-1)*(1+r*q)
                assert w[r]/z[r] == b/(1+r*q)
                assert w[r]/z[r] <= b+2
                near = max(near, w[r]/z[r]-b)
                misses += int(w[r]/z[r] > b)
                cases += 1
    assert near > F(1999999, 10**6) and misses
    print('parity laws', cases, 'orientations', states, 'failures without correction', misses)


def entropy(p, q):
    ix = p > 0
    return np.sum(p[ix]*np.log(p[ix]/q[ix]))


def check_tilt():
    # The omitted two steps close each path. Each wall string is drawn ONCE
    # from the ordinary circle, then both paths are drawn given that string.
    rng = np.random.default_rng(25202)
    records = count = 0
    worst = 0.
    for n, m, rep in product((2, 3), range(1, 5), range(3)):
        left = np.exp(rng.uniform(-2, 2, size=(2, n, n)))
        d = left@left.transpose(0, 2, 1)
        norm = np.linalg.eigvalsh(d.sum(axis=0))[-1]
        left /= np.sqrt(norm)
        d /= norm
        k = d.sum(axis=0)
        rem = k@k
        z = np.trace(np.linalg.matrix_power(k, m+2))
        states = np.array(list(product(range(n), repeat=m+1)))
        eta = np.zeros_like(d)
        p = c = logcost = total = 0.
        for w in product(range(2), repeat=m):
            same = [d[a, states[:, j], states[:, j+1]] for j, a in enumerate(w)]
            path = np.prod(same, axis=0)*rem[states[:, -1], states[:, 0]]/z
            pair = np.outer(path, path)/path.sum()
            total += pair.sum()
            s = np.ones_like(pair)
            psi = np.zeros_like(pair)
            for j, a in enumerate(w):
                aa = np.outer(same[j], same[j])
                cross = d[a, states[:, j, None], states[None, :, j+1]]
                bb = cross*cross.T
                s *= ((aa-bb)/(aa+bb))**2
                psi += 2*bb/(aa+bb)
            wt = pair*s
            p += wt.sum()
            c += np.sum(wt*psi)
            logcost -= np.sum(wt[s > 0]*np.log(s[s > 0]))
            marginal = wt.sum(axis=1)/m
            for j, a in enumerate(w):
                np.add.at(eta[a], (states[:, j], states[:, j+1]), marginal)
            records += pair.size
        assert abs(total-1) < 2e-13 and p > 0
        eta = (eta+eta.transpose(0, 2, 1))/(2*p)
        f = np.sqrt(eta.sum(axis=(0, 2)))
        q = d*np.outer(f, f)
        j = eta/q
        ins = (d*j).sum(axis=0)
        assert np.linalg.norm(ins@f-f) < 2e-12
        assert abs(np.linalg.norm(ins, 2)-1) < 2e-12
        loss = entropy(eta, q)
        cap = np.log(np.trace(rem)/z)-np.log(p)
        assert c <= logcost+2*p+1e-12
        assert m*loss+logcost/p <= cap+1e-10
        assert m*loss+c/p <= cap+2+1e-10
        assert loss+1e-11 >= -np.log(q.sum()) and q.sum() < 1+1e-11
        for cutoff in (.125, .5, 1., 3., 8.):
            jn = (d*np.minimum(j, cutoff)).sum(axis=0)
            assert np.linalg.norm(jn, 2) <= 1+1e-11
            assert np.trace(np.linalg.matrix_power(jn, m)@rem) <= np.trace(rem)+1e-11
        worst = max(worst, (m*loss+c/p)/(cap+2))
        count += 1
    print('closed tilted paths', count, 'paired records', records,
          'largest SLV10 ratio', round(worst, 8))


def check_cut():
    rng = np.random.default_rng(25203)
    count = swaps = 0
    fail_abs = 0
    for n in range(2, 6):
        for _ in range(10):
            a = rng.integers(1, 60, (2, n))
            b = rng.integers(1, 60, (2, n))
            raw = a*b
            k = raw/raw.sum(axis=1, keepdims=True)
            cross = a@b.T
            ratio = F(int(cross[0, 1]*cross[1, 0]), int(cross[0, 0]*cross[1, 1]))
            affinity = np.sqrt(k[0]*k[1]).sum()
            assert affinity**2 <= min(1, float(ratio))+1e-12
            assert affinity**2 <= float(2*ratio/(1+ratio))+1e-12
            fail_abs += int(affinity**2 > float(2*min(1, ratio)/(1+ratio))+1e-12)
            v = rng.random(n)
            v /= v.sum()
            assert ((np.sqrt(k)@np.sqrt(v))**2).sum() <= 1+affinity+1e-12
            first = second = F()
            z = int(raw[0].sum()*raw[1].sum())
            for i, j in product(range(n), repeat=2):
                m, r = int(raw[0, i]*raw[1, j]), int(raw[0, j]*raw[1, i])
                q = F(m-r, m+r)
                first += F(m, z)*q
                second += F(m, z)*q*q
                swaps += 1
            assert first == second
            assert .5*float(second)-1e-12 <= 1-affinity**2 <= float(second)+1e-12
            count += 1
    assert fail_abs
    print('open middle cuts', count, 'exact swaps', swaps,
          'absolute-orientation failures', fail_abs)


def check_spectrum():
    rng = np.random.default_rng(25204)
    count = tested = 0
    for n in range(2, 10):
        for _ in range(15):
            left = rng.uniform(.05, 1, (n, n))
            k = left@left.T+np.diag(rng.uniform(.5, 3, n))
            t, u = np.linalg.eigh(k)
            k /= t[-1]
            t /= t[-1]
            phi = np.abs(u[:, -1])
            loss = rng.random((n, n))
            b = k*(loss+loss.T)/2
            b0 = (b@phi)/phi
            x = rng.random(n)
            x /= np.linalg.norm(x)
            w = x/phi
            cost = np.sum(b*np.outer(phi, phi)*(w[:, None]-w)**2)/2
            assert abs(cost-(x@(b0*x)-x@b@x)) < 2e-12
            assert cost <= 1-x@k@x+2e-12
            for rank in range(1, n):
                basis = u[:, -rank:]
                projected = basis@(x@basis)
                v = projected/np.linalg.norm(projected)
                r = np.linalg.norm(x-projected)
                p, q = (a@(b0*a) for a in (x, v))
                assert r*r*(1-t[-rank-1]) <= 1-x@k@x+1e-11
                assert np.sqrt(q)+1e-11 >= np.sqrt(p*(1-r*r))-np.sqrt(1-p)*r
                value = np.linalg.eigvalsh(basis.T@b@basis)[-1]
                assert value >= q-(1-t[-rank])-1e-11
                for h in range(1, 4):
                    rem = np.linalg.matrix_power(k, h)
                    tr = np.trace(b@rem@b@rem)
                    assert tr+1e-11 >= t[-rank]**(2*h)*value**2
                    count += 1
                tested += 1
    print('ground transform and spectral projections', tested, 'mirror bounds', count)


def check_binary():
    result = []
    for j in range(1, 17):
        m = 2**j
        a = .5*(1+math.exp(-2/m))
        d = 1-a
        outer = .5*(1+math.exp(-6))
        z = 1+math.exp(-8)
        p = 2*(outer/z)**2*(a*(a*a-d*d)/(a*a+d*d))**(2*m)
        half = .5*(1+math.exp(-1/m))
        l = np.array([[half, 1-half], [1-half, half]])
        posterior = l[:, None, :]*l[None, :, :]
        gram = np.einsum('abx,aby->xy', np.sqrt(posterior), np.sqrt(posterior))/2
        value = np.linalg.eigvalsh(gram)[-1]
        result.append((p, value))
    assert abs(result[-1][0]-2*(outer/z)**2*math.exp(-2)) < 1e-5
    assert abs(result[-1][1]-.5) < 2e-5
    print('binary threshold', len(result), 'last lower bound and affinity', result[-1])


# Quaternion group ordered as 1, i, j, k, -1, -i, -j, -k.
def qmul(a, b):
    i, j = int(a) % 4, int(b) % 4
    s = int(a)//4 ^ int(b)//4
    if i and j:
        s ^= int(i == j or (i-j) % 3 == 1)
    return (i ^ j)+4*s


def qinv(a):
    return int(a) ^ (4 if int(a) % 4 else 0)


def qprod(*items):
    a = 0
    for b in items:
        a = qmul(a, b)
    return a


def check_wilson():
    rng = np.random.default_rng(25205)
    shape = (6, 7, 2, 2)
    count = words = 0
    for _ in range(4):
        field = rng.integers(0, 8, shape+(4,))
        center = field.copy()
        center[:, 1, :, :, 1] ^= 4
        gauge = field.copy()
        sign = np.zeros(shape, dtype=int)
        sign[1:5, 2:6, :, :] = 4
        for u in range(4):
            gauge[..., u] ^= sign ^ np.roll(sign, -1, axis=u)
        for p in np.ndindex(*shape):
            for i in range(4):
                for j in range(i+1, 4):
                    pi, pj = list(p), list(p)
                    pi[i] = (pi[i]+1) % shape[i]
                    pj[j] = (pj[j]+1) % shape[j]
                    def face(x):
                        return qprod(x[p+(i,)], x[tuple(pi)+(j,)],
                                     qinv(x[tuple(pj)+(i,)]), qinv(x[p+(j,)]))
                    assert face(field) == face(center) == face(gauge)
                    count += 1
        for t, y, z in product(range(1, 5), range(2), range(2)):
            def word(x):
                return qprod(*x[t, :3, y, z, 1])
            assert word(center) == word(gauge) == word(field) ^ 4
            assert gauge[5, 1, y, z, 1] == field[5, 1, y, z, 1]
            for x in (0, 3):
                for u in ((0, 2, 3) if t < 4 else (2, 3)):
                    assert field[t, x, y, z, u] == gauge[t, x, y, z, u]
            words += 1
    print('Q8 Wilson faces', count, 'one-arm gauge words', words)


def check_area():
    # Finite Q8 analogue of the convolution and genus-one boundary integral.
    p = [9, 3, 3, 3, 1, 3, 3, 3]
    n0 = sum(p)
    vals = [p]
    comm = [qprod(x, y, qinv(x), qinv(y)) for x, y in product(range(8), repeat=2)]
    for _ in range(12):
        vals.append([sum(vals[-1][x]*p[qmul(qinv(x), z)] for x in range(8))
                     for z in range(8)])
    chars = [[(-1)**((a & x).bit_count()) for x in range(8)] for a in range(4)]
    chars += [[2, 0, 0, 0, -2, 0, 0, 0]]
    lamb = [F(sum(a*b for a, b in zip(c, p)), n0*c[0]) for c in chars]
    check = 0
    for n, m in product(range(1, 7), repeat=2):
        total = 0
        for z in range(8):
            ext = F(8*sum(vals[m-1][qmul(qinv(z), u)] for u in comm), 64*n0**m)
            assert ext == sum(t**m*F(c[z], c[0]) for t, c in zip(lamb, chars))
            total += F(vals[n-1][z], n0**n)*ext
            check += 1
        assert total == sum(t**(n+m) for t in lamb)
    # SU(2) scalar character identities for 1 - cos(theta) in [0, 1].
    moment = 0
    for d, n in product(range(3, 15), range(1, 22)):
        a, b = F(1, d*d), F(2, d**4)
        t, u = 1-a, 1-F(8, 3)*a+F(4, 3)*b
        v = F(5, 4)-2*t**n+F(3, 4)*u**n
        assert 0 <= v <= n*b+3*n*n*a*a
        moment += 1
    print('Q8 boundary contractions', check, 'SU(2) moment bounds', moment)


def check_twist_motion():
    # A sheet changes the sign of the tx faces through one x seam.
    # Check its coboundary on a 4D torus while keeping every observed link fixed.
    shape = (12, 7, 2, 2)
    observed = np.zeros(shape+(4,), dtype=bool)
    for a in (1, 7):
        for x in (0, 2, 4):
            observed[a:a+4, x, :, :, 0] = True
            observed[a:a+5, x, :, :, 2:] = True
        observed[a+1:a+4, :4, :, :, 1:] = True
        observed[a+1:a+3, :4, :, :, 0] = True
        observed[a:a+4, 5, :, :, :] = True
    def verify(change, expected):
        assert not np.any(change[observed])
        for i, j in product(range(4), repeat=2):
            if i >= j:
                continue
            curl = (change[..., i] ^ np.roll(change[..., i], -1, axis=j)
                    ^ change[..., j] ^ np.roll(change[..., j], -1, axis=i))
            assert np.array_equal(curl, expected if (i, j) == (0, 1)
                                  else np.zeros_like(expected))
    count = 0
    for seam, arm, signs in product(range(4), range(2), product(range(2), repeat=2)):
        expected = np.zeros(shape, dtype=bool)
        change = np.zeros_like(observed)
        for active, t, dest, direction in zip(
                signs, (0, 6), ((1, 4), (10, 7))[arm], ((1, -1), (-1, 1))[arm]):
            if not active:
                continue
            expected[t, 6] ^= True
            expected[dest, seam] ^= True
            change[t, seam+1:, :, :, 0] ^= True
            while t != dest:
                change[(t+(direction == 1)) % 12, seam, :, :, 1] ^= True
                t = (t+direction) % 12
        verify(change, expected)
        count += 1
    change = np.zeros_like(observed)
    change[1:7, 6, :, :, 1] = True
    expected = np.zeros(shape, dtype=bool)
    expected[[0, 6], 6] = True
    verify(change, expected)
    print('two sheets with fixed observations', count+1, 'faces', (count+1)*6*math.prod(shape))


def check_projector():
    rng = np.random.default_rng(25206)
    count = wrong = signs = 0
    for n, m, _ in product((4, 6, 8), range(2, 7), range(12)):
        flip = np.arange(n) ^ 1
        d = rng.integers(1, 20, size=(m, n, n))
        d += d[:, flip][:, :, flip]
        p = d+d[:, :, flip]  # twice the even kernel
        v = rng.integers(0, n, size=m+1)
        right = math.prod(int(p[j, v[j], v[j+1]]) for j in range(m))
        raw = 0
        inserted = [0]*m
        for seq in product(range(2), repeat=m-1):
            x = v ^ np.array((0,)+seq+(0,))
            values = [int(d[j, x[j], x[j+1]]) for j in range(m)]
            w = math.prod(values)
            raw += w
            for j in range(m):
                inserted[j] += w//values[j]*int(p[j, x[j], x[j+1]])
            signs += 1
        assert all(value == right for value in inserted)
        wrong += int(2*raw != right)
        count += m
    assert wrong > 20
    print('single even insertion positions', count, 'inner signs', signs,
          'failures without projection', wrong)


def check_letters():
    rng = np.random.default_rng(25207)
    count = 0
    for n, alphabet, rep in product(range(1, 10), range(2, 8), range(40)):
        q = rng.integers(1, 40, size=(n, alphabet)).tolist()
        if rep == 0:
            q = [[1, 1]+[0]*(alphabet-2)]*n
        r = sorted((math.prod(F(row[j], sum(row)) for row in q)
                    for j in range(alphabet)), reverse=True)
        assert r[1] <= F(1, 2**n)
        assert r[0]*r[1] <= F(1, 4**n)
        count += 1
    print('second-letter bounds', count)


def rank_mod_two(rows):
    basis = {}
    for value in rows:
        while value:
            i = value.bit_length()-1
            if i not in basis:
                basis[i] = value
                break
            value ^= basis[i]
    return len(basis)


def check_flat():
    # A set of fair signs transformed linearly has entropy equal to the rank
    # in bits. This verifies both conditional independences with full walls.
    count = sectors = 0
    for shape in ((8, 4, 2, 2), (9, 5, 2, 3), (10, 6, 3, 2)):
        sites = list(np.ndindex(*shape))
        index = {p: i for i, p in enumerate(sites)}
        nv = len(sites)
        def shift(p, i):
            v = list(p)
            v[i] = (v[i]+1) % shape[i]
            return tuple(v)
        def bit(p, i):
            return 1 << (4*index[p]+i)
        def flat(p, i):
            h = (1 << (nv+i)) if p[i] == shape[i]-1 else 0
            return (1 << index[p]) ^ (1 << index[shift(p, i)]) ^ h
        def curl(v, p, i, j):
            return v(p, i) ^ v(shift(p, i), j) ^ v(shift(p, j), i) ^ v(p, j)
        faces = [(p, i, j) for p in sites for i in range(4) for j in range(i+1, 4)]
        a = [curl(bit, p, i, j) for p, i, j in faces]
        assert rank_mod_two(a) == 3*nv-3
        assert not any(curl(flat, p, i, j) for p, i, j in faces)
        assert rank_mod_two(flat(p, i) for p in sites for i in range(4)) == nv+3
        for lo, hi in product((0, 1), repeat=2):
            twisted = [row ^ ((1 << (4*nv)) if
                       (i, j) == (0, 1) and p[1] == 0 and
                       ((lo and p[0] == 1) or (hi and p[0] == 5)) else 0)
                       for row, (p, i, j) in zip(a, faces)]
            assert rank_mod_two(twisted) == 3*nv-3+(lo ^ hi)
            sectors += 1
        for width in range(1, shape[1]):
            w = [flat(p, i) for p in sites for i in (0, 2, 3)
                 if p[1] in (0, width) and 1 <= p[0] <= 6-(i == 0)]
            def room(left, right, extra=0):
                return [flat(p, i) ^ (extra if i == 1 and p[1] == 0 else 0)
                        for p in sites for i in range(4)
                        if left <= p[0] <= right-(i == 0) and
                        ((i == 1 and p[1] < width) or
                         (i != 1 and 0 < p[1] < width))]
            def info(g, r):
                return (rank_mod_two(w+g)+rank_mod_two(w+r)
                        -rank_mod_two(w)-rank_mod_two(w+g+r))
            r = room(1, 1)+room(6, 6)
            assert info(room(2, 5), r) == 1
            assert info(room(2, 5, 1 << (nv+4)), r) == 0
            ends = room(1, 1, 1 << (nv+4))+room(6, 6, 1 << (nv+5))
            assert info(room(3, 3), ends) == 0
            count += 1
    print('four-dimensional flat sectors', sectors, 'conditional rank triples', count)


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    check_parity()
    check_tilt()
    check_cut()
    check_spectrum()
    check_binary()
    check_wilson()
    check_area()
    check_twist_motion()
    check_projector()
    check_letters()
    check_flat()
    if '--lean' in sys.argv:
        lean()
    print('SLV finite checks OK')

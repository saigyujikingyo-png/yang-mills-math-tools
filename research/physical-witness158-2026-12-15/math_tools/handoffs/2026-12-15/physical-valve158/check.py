"""Deterministic, offline checks for HV158. Python 3 and NumPy, no file I/O."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, exp, log, pi, sqrt, tanh
import os

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

ERROR = 0.0


def same(left, right, tol=4e-11):
    global ERROR
    a, b = np.asarray(left), np.asarray(right)
    dist = np.max(np.abs(a - b) / np.maximum(1, np.maximum(np.abs(a), np.abs(b))))
    assert dist < tol, (a, b, dist)
    ERROR = max(ERROR, float(dist))


def rank(n, pairs):
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    count = 0
    for u, v in pairs:
        i, j = find(u), find(v)
        if i != j:
            parent[i] = j
            count += 1
    return count


def shift(u, i, shape, step=1):
    return u[:i] + ((u[i] + step) % shape[i],) + u[i+1:]


def check_cubes():
    # An edge in a reflected array is indexed by direction and transverse parity.
    bits = list(product(range(2), repeat=3))
    classes = [(i, j) for i in range(3) for j in product(range(2), repeat=2)]
    shape = (4, 6, 8)
    sites = list(product(*map(range, shape)))
    ids = {u: a for a, u in enumerate(sites)}
    lifted = defaultdict(list)
    for a, u in enumerate(sites):
        for i in range(3):
            transverse = tuple(x % 2 for x in u[:i]+u[i+1:])
            lifted[i, transverse].append((a, ids[shift(u, i, shape)]))
    v = len(sites)
    loss = []
    for mask in range(1 << 12):
        base = set()
        pairs = []
        tiny = []
        for h, (i, transverse) in enumerate(classes):
            if not mask >> h & 1:
                continue
            ends = [transverse[:i]+(j,)+transverse[i:] for j in (0, 1)]
            base.update(ends)
            tiny.append(tuple(map(bits.index, ends)))
            pairs.extend(lifted[i, transverse])
        j, b = len(tiny), len(base)
        assert 4*len(pairs) == v*j
        assert 8*len({w for pair in pairs for w in pair}) == b*v
        r = rank(v, pairs)
        assert 3*(r+1) >= len(pairs)
        assert 8*min(shape)*r >= (min(shape)-1)*b*v
        if 0 < j < 12:
            assert 3*b-2*j >= 2
            loss.append(3*b-2*j)
        if rank(8, tiny) == b-1 and j >= 2:
            assert 3*(b-1)-j >= 3
    assert min(loss) == 2 and loss.count(2) == 12
    return len(loss)+2


def check_swap():
    # A mixed vertex has at least four mixed incident corners.
    for colours in product(range(2), repeat=6):
        mixed = sum(len({colours[2*i+pick[i]] for i in range(3)}) == 2
                    for pick in product(range(2), repeat=3))
        assert (mixed >= 4) if len(set(colours)) == 2 else (mixed == 0)
    # Weighted matching partition on a cube. Test one-edge increments in 12 orders.
    edges = [(u, u ^ (1 << i)) for u in range(8)
             for i in range(3) if not u >> i & 1]
    for order in range(12):
        v = .029*(order+1)
        terms = {0: 1.}
        for j, (u, w) in enumerate(edges[order:]+edges[:order]):
            amount = v*((19*j+13*order) % 31+1)/31
            pair = (1 << u) | (1 << w)
            old = sum(terms.values())
            for mask, val in tuple(terms.items()):
                if not mask & pair:
                    key = mask | pair
                    terms[key] = terms.get(key, 0.)+amount*val
            assert sum(terms.values()) >= old*(1+amount/(1+v)**10)-1e-13
    # Enumerate colours on every edge of a cube. Internal adjacency of the
    # three-edge stars suffices here; the periodic argument uses six-edge stars.
    multiplicity = defaultdict(int)
    for word in range(1 << len(edges)):
        at = [set() for _ in range(8)]
        for i, (u, v) in enumerate(edges):
            at[u].add((word >> i) & 1)
            at[v].add((word >> i) & 1)
        bad = tuple(u for u in range(8) if len(at[u]) > 1)
        assert len(bad) != 1
        multiplicity[bad] += 1
    for bad, quantity in multiplicity.items():
        assert quantity <= 2**(1+2*len(bad))
    return 64, 12*12, sum(multiplicity.values())


def contour_check(n, colors):
    # Cube centres are sites. A primal separating face is a dual edge.
    shape = (n,)*3
    sites = list(colors)
    wall = {(x, i) for x in sites for i in range(3)
            if colors[x] != colors[shift(x, i, shape)]}
    graph = {e: set() for e in wall}
    for x in sites:
        for i, j in combinations(range(3), 2):
            circle = [(x, i), (x, j), (shift(x, i, shape), j),
                      (shift(x, j, shape), i)]
            hit = [e for e in circle if e in wall]
            assert len(hit) % 2 == 0
            for e in hit:
                graph[e].update(hit)
    left = wall.copy()
    recovered = {x: 0 for x in sites}
    wraps = pieces = 0
    while left:
        face = left.pop()
        component, stack = {face}, [face]
        while stack:
            for e in graph[stack.pop()]:
                if e in left:
                    left.remove(e)
                    component.add(e)
                    stack.append(e)
        pieces += 1
        b = len(component)
        if b >= n*n:
            wraps += 1
            continue
        root = sites[0]
        paint, stack = {root: 0}, [root]
        while stack:
            u = stack.pop()
            for i in range(3):
                v = shift(u, i, shape)
                color = paint[u] ^ ((u, i) in component)
                if v not in paint:
                    paint[v] = color
                    stack.append(v)
                assert paint[v] == color
        if 2*sum(paint.values()) > len(sites):
            paint = {x: 1-a for x, a in paint.items()}
        subset = [x for x in sites if paint[x]]
        a = len(subset)
        projections = [len({x[:i]+x[i+1:] for x in subset}) for i in range(3)]
        assert np.prod(projections) >= a*a
        assert max(projections)*2*n <= 2*a+n*b
        assert a <= (b/(2*(1-2**(-1/3))))**1.5 + 1e-8
        for x in subset:
            recovered[x] ^= 1
    if not wraps:
        assert len({recovered[x]^colors[x] for x in sites}) == 1
    return pieces, wraps


def check_contours():
    test = pieces = wraps = 0
    for n in (2, 4, 5, 6):
        sites = list(product(range(n), repeat=3))
        for r in range(256 if n == 2 else 52):
            def color(j, x):
                if n == 2:
                    return (r >> j) & 1
                if r == 0:
                    return int(x[0] < n//2)
                if r < 4:
                    return int(x in ((0, 0, 0), (r, r, r)))
                return int((23*j*j+11*r*j+r*r+5*j**3) % 113 < 2*r)
            a, b = contour_check(n, {x: color(j, x) for j, x in enumerate(sites)})
            pieces += a
            wraps += b
            test += 1
    assert pieces > wraps > 0
    return test, pieces, wraps


def check_sparse_model():
    # Frozen endpoints and q identical time colours. A retained forest costs one.
    # The 2x2x2 torus has 12 parallel pairs and exactly 2^24 edge subsets.
    # Summing occupied pairs first produces the multiplicity of every (j, rank).
    table = defaultdict(int)
    pairs = [(a, a ^ (1 << i)) for a in range(8) for i in range(3) if a < a ^ (1 << i)]
    assert len(pairs) == 12
    for mask in range(4096):
        edges = [e for i, e in enumerate(pairs) if mask >> i & 1]
        k = len(edges)
        r = rank(8, edges)
        for doubles in range(k+1):
            j = k+doubles
            assert 3*(r+1) >= j
            table[j, r] += comb(k, doubles)*2**(k-doubles)
    assert sum(table.values()) == 2**24
    for j in range(25):
        assert sum(c for (a, _), c in table.items() if a == j) == comb(24, j)
    assert table[24, 7] == 1 and table[23, 7] == 24 and table[1, 1] == 24
    assert min(r*24-7*j for (j, r) in table if 0 < j < 24) == 7
    # A finite-volume sign check for the shift. N=24, one vacancy gives 1-2/N.
    count = np.array([j for j, r in table])
    ranks = np.array([r for j, r in table])
    weights = np.log(np.asarray(list(table.values()), dtype=float))
    ratios = []
    for exponent in [12, 20, 32, 48, 64, 88, 112]:
        ell = exponent*log(2)
        base = weights-(ranks-7*count/24)*ell
        def mean(shift_t):
            w = np.exp(base+shift_t*count)
            return w @ count / w.sum()
        lo, hi = -1., 1.
        for _ in range(80):
            mid = (lo+hi)/2
            if mean(mid) > 12:
                hi = mid
            else:
                lo = mid
        assert mean(0) > 12 and mid < 0
        ratios.append(-mid*exp(ell*7/24))
    assert abs(ratios[-1]-(1-2/24)) < 1e-4
    return ratios


def quat(a, b):
    x, y = a[:1], b[:1]
    u, v = a[1:], b[1:]
    return np.r_[x*y-u@v, x*v+y*u+np.cross(u, v)]


def check_sphere():
    t = np.arange(1, 256*4*8+1).reshape(-1, 8, 4)
    rows = np.sin(.017*t*t)+np.cos(1.03*t)
    rows /= np.linalg.norm(rows, axis=2, keepdims=True)
    inv = np.array([1, -1, -1, -1])
    def loop(g):
        return quat(quat(g[0], g[1]), quat(g[2]*inv, g[3]*inv))[0]
    for x in rows[:256]:
        f = 1-(x[:4]*x[4:]).sum(1)
        other = 2-loop(x[:4])-loop(x[4:])
        assert max(f) <= 5*(f.sum()-max(f)+other)+1e-12
    ang = pi*np.arange(1, 2049)/2049
    wt = 2*np.sin(ang)**2/2049
    same(sum(wt), 1)
    def haar(b):
        return wt @ np.exp(-b*(1-np.cos(ang)))
    for beta in [.1, 1., 2., 4., 16., 64., 1024., 4096.]:
        c = haar(beta)
        for s in (.02, .125, .9, .99):
            assert haar(beta*s)/c <= s**(-1.5)+1e-10
        if beta > 1000:
            assert abs(c*beta**1.5-sqrt(2/pi)) < 4e-4
    return 256


def q8_graph(beta):
    # Three edges joining two sites. Gauss invariants are orbits of simultaneous
    # left and right actions on all three edges, preserving both vertex gauges.
    g = np.vstack((np.eye(4), -np.eye(4)))
    mul = np.array([[int(np.argmax(g@quat(a, b))) for b in g] for a in g])
    inverse = np.argmax(mul == 0, axis=1)
    configs = np.indices((8,)*3).reshape(3, -1)
    codes = [64, 8, 1]
    representatives = np.minimum.reduce([codes @ mul[mul[l, configs], r]
                                         for l, r in product(range(8), repeat=2)])
    values, reps = np.unique(representatives, return_index=True)
    S = (representatives[:, None] == values).astype(float)
    S /= np.linalg.norm(S, axis=0)
    assert S.shape == (512, 28)
    left = configs[:, reps]
    W = np.exp(-beta*(1-g[:, 0]))
    c = W.mean()
    kernel = W[mul[:, inverse]]/W.sum()
    p = np.ones((8, 8))/8
    mag = np.prod([W[mul[configs[i], inverse[configs[j]]]]
                   for i, j in combinations(range(3), 2)], axis=0)
    V = S.T @ (np.sqrt(mag)[:, None]*S)
    ops = []
    for mask in range(8):
        kernels = [kernel if mask >> j & 1 else p for j in range(3)]
        electric = np.kron(kernels[0], np.kron(*kernels[1:]))
        E = S.T @ electric @ S
        op = V@E@V
        assert np.linalg.eigvalsh(op).min() > -1e-12
        ops.append(op)
        # Direct integration over two time links before taking any matrix trace.
        actual = np.zeros((28, 28))
        for l, r in product(range(8), repeat=2):
            transformed = mul[mul[l, left], r]
            f = np.ones_like(actual)
            for j in range(3):
                if mask >> j & 1:
                    f *= W[mul[left[j, :, None], inverse[transformed[j]]]]/c
            actual += f/64
        assert np.max(actual) <= c**(int(mask != 0)-mask.bit_count())+1e-10
        if mask.bit_count() <= 1:
            same(actual, 1)
        mult = np.bincount(np.searchsorted(values, representatives))
        same(E, actual*np.sqrt(np.outer(mult, mult))/512)
    vals = np.linalg.eigvalsh(ops[-1])
    assert sum(np.linalg.eigvalsh(ops[0]) > 1e-10) == 1
    return np.array(ops)/vals[-1], c


def check_transfer():
    cases = 0
    power = np.linalg.matrix_power
    K = np.arange(8)
    bits = (K[:, None] >> np.arange(3)) & 1
    a = bits.sum(1)
    for beta in [.15, .8, 2., 5.]:
        ops, c = q8_graph(beta)
        T = ops[-1]
        for h in (4, 8, 12):
            def bridge(length):
                return power(T, length-1) @ ops

            def Z(length):
                return np.trace(power(T, length))

            def A(length):
                return np.trace(bridge(length)[0])

            u = bridge(h)
            w = np.trace(u, axis1=1, axis2=2)
            pair = np.einsum("aij,bji->ab", u, u)
            same(pair, pair.T)
            assert np.linalg.eigvalsh(pair).min() > -1e-11
            d, Q = np.linalg.eigh(T)
            half = (Q*np.maximum(d, 0)**((h-1)/2))@Q.T
            for mark in (0, 1, 2, 3, 5, 6):
                a0 = .173+mark/17
                L = half @ ops[mark] @ half
                diff = L/a0-power(T, h)
                same(np.trace(L), w[mark])
                same(np.trace(L@L), pair[mark, mark])
                same(np.trace(L@power(T, h)), pair[mark, 7])
                same(np.sum(diff**2)/Z(2*h),
                     1+(pair[mark, mark]/a0**2-2*pair[mark, 7]/a0)/Z(2*h))
            same(w[0], A(h))
            same(w[-1], Z(h))
            same(pair[0, 0], A(h)**2)
            same(pair[-1, -1], Z(2*h))
            for t in (-5., -2., -.8, .1, 1., 4.):
                v = np.exp(t*a)
                J = v@w
                gram = pair*np.outer(v, v)
                F = gram.sum()
                probs = gram/F
                m = probs.sum(1)
                for obs in [a, a >= 2, bits[:, 0], w]:
                    obs = obs.astype(float)
                    assert obs@probs@obs >= (obs@m)**2-1e-12
                C = np.tensordot(v, ops, axes=1)
                same(J, np.trace(power(T, h-1)@C))
                same(F, np.trace(power(power(T, h-1)@C, 2)))
                for law in (m, v*w/J):
                    pe = bits[:, 0]@law
                    same(pe, a@law/3)
                    assert 1/(1+exp(-t))-1e-12 <= pe <= 1/(1+c*exp(-t))+1e-12
                if t >= 0:
                    y = exp(-t)
                    Y1, Y2 = J*exp(-3*t), F*exp(-6*t)
                    B = sum(y**(3-int(a[i]))*ops[i] for i in range(8))
                    H = power(T, h-1)@B
                    same(Y1, np.trace(H))
                    same(Y2, np.trace(H@H))
                    same(np.trace(H@power(T, h)),
                         np.trace(power(T, 2*h-1)@B))
                cases += 1
            X = Z(h)**2/Z(2*h)
            j = .5*log(Z(h)*Z(32*h))-log(Z(33*h//2))
            s, l = h//2, 16*h
            specs = [((h,),), ((h, h),), ((s, s), (l, l)), ((s, l), (s, l))]
            roots = []
            for geometry in specs:
                def trial(mask):
                    ans = 1.
                    for circle in geometry:
                        mat = np.eye(28)
                        for segment in circle:
                            mat = mat @ bridge(segment)[mask]
                        ans *= np.trace(mat)
                    return ans
                m = sum(map(len, geometry))
                empty = np.prod([A(x) for circle in geometry for x in circle])
                full = np.prod([Z(sum(circle)) for circle in geometry])
                same(trial(0), empty)
                same(trial(7), full)
                roots.append(log(empty/full)/(3*m))
            a1, a2, a3, a4 = roots
            same(6*(a2-a1), log(X))
            same(12*(a4-a3), 2*j)
            r = 1/(1+exp(6*(a2-a1)))
            q = 1/(1+exp(12*(a4-a3)))
            same(1/(1+(1-r)/r*(1-2*q)/q), 1/(1+X*np.expm1(2*j)))
            s0 = 1/X
            # Check the geometric series including the exact tail.
            ratio = (1-s0)*exp(-2*j)
            total = sum(s0*(1-s0)**(k-1)*exp(-2*k*j) for k in range(1, 65))
            same(total/(1-ratio**64), 1/(1+X*np.expm1(2*j)))
    return cases


def corner_bounds(n=256):
    # Rational integral brackets from H=(8 + sum(2 cos k_j))/16.
    def conv(a, b):
        return [sum(comb(i, j)*a[j]*b[i-j] for j in range(i+1)) for i in range(n+2)]
    a = [comb(j, j//2) if j % 2 == 0 else 0 for j in range(n+3)]
    b = [a[j]-a[j+1]//2 for j in range(n+2)]
    h = [8**j for j in range(n+2)]
    base = conv(a, a)
    ret = conv(h, conv(base, base))
    signed = conv(h, conv(base, conv(b, b)))
    assert min(signed) > 0
    lo = Fraction(sum(signed[j]*16**(n-1-j) for j in range(n)), 16**n)
    hi = lo+Fraction(16*ret[n]-ret[n+1], 16**(n+1))
    assert Fraction("0.10778128") < lo < hi < Fraction("0.10778148")
    assert Fraction("1.07398089")**2*(1-4*lo**2)**3 < 1
    assert Fraction("1.07398119")**2*(1-4*hi**2)**3 > 1
    return lo, hi


def check_heat():
    # Hodge, signs in the reflected covariance, and the line-average estimate.
    n = 24
    z = 2-2*np.cos(2*pi*np.arange(n)/n)
    k = np.ix_(z, z, z, z)
    delta = sum(k)
    inv = np.zeros_like(delta)
    np.divide(1, delta, where=delta > 1e-13, out=inv)
    proj = (k[0]+k[1])*inv
    b = np.mean(k[1]*k[2]*inv/4)
    u = np.exp(2j*pi*np.arange(n)/n)-1
    same(b, (u[None, :, None, None]*u[None, None, :, None].conj()*inv).mean())
    same((k[1]*k[2]*delta/4).mean(), 10)
    mat = np.array([[.5, b], [b, .5]])
    same(np.linalg.det(np.eye(2)-mat)**(-1.5), 8*(1-4*b*b)**(-1.5))
    same(proj.mean(), (1-1/n**4)/2)
    h = 1-delta/16
    lines = np.fft.ifft(proj.mean((1, 2, 3))).real
    i = np.arange(n//2)
    hankel = -lines[i[:, None]+i[None, :]+1]
    assert np.linalg.eigvalsh(hankel).min() > -1e-11
    for s in range(1, n//2):
        assert 2*lines[2*s] <= -lines[2*s-1]-lines[2*s+1]+1e-12
    for s in range(1, n+1):
        value = np.sum(lines[(np.arange(s)[:, None]-np.arange(s)) % n])
        assert value <= s*lines[0]+1e-12
    for r in [1, 2, 3, 5, 8, 11]:
        g = np.fft.ifftn(h**r).real
        same(g.sum(), 1)
        assert g.min() > -1e-12
        assert np.diff(g[:n//2+1], axis=0).max() < 1e-12
        coeff = (2*np.arange(n//2)+1)*(-np.diff(g[:n//2+1], axis=0).sum((1, 2, 3)))
        same(coeff.sum(), 1)
        same(coeff @ (1/(2*np.arange(n//2)+1)), g[0].sum())
        same(g[0].sum(), np.mean((1-z/16)**r))
        score = (1-h**r)*proj
        same(score.mean(), (1-g[(0,)*4])/2)
        same(score, sum(h**j for j in range(r))*(k[0]+k[1])/16)
    # Local Fourier symbol on an arbitrary cochain.
    for j in range(1, 18):
        d = np.exp(1j*j*np.array([.19, .47, .93, .72]))-1
        def wedge(degree):
            a = list(combinations(range(4), degree))
            b = list(combinations(range(4), degree+1))
            mat = np.zeros((len(b), len(a)), dtype=complex)
            for row, trans in enumerate(b):
                for t, axis in enumerate(trans):
                    mat[row, a.index(trans[:t]+trans[t+1:])] = (-1)**t * d[axis]
            return mat
        A, B = wedge(1), wedge(2)
        D = A@A.conj().T + B.conj().T@B
        same(D, np.eye(6)*np.vdot(d, d))
        same(B@A, 0)
    return 6, 17


def check_controls():
    assert 36*log(12)/10**5 < 1/960
    cstar = 1+32*(log(1024/713)-5/16)
    assert 2.58 < cstar < 2.584
    same(cstar, 1+32*sum(-log(1-a)-a for a in [9/32, 1/32]))
    def pair(w):
        return log(np.expm1(-16.5*w)**2 / (np.expm1(-w)*np.expm1(-32*w)))
    same(pair(1e-8), log(33**2/128))
    for w in [pi, pi/2, .5, .01, 1e-5]:
        x = 1/tanh(w/2)**2
        j = pair(w)
        assert x > 1 and j > 0
        for pol in [2, 6]:
            p = 1/(1+x**pol*np.expm1(2*pol*j))
            assert 0 < p < 1
    # Conditional Bernoulli-to-Poisson and the logarithmic truncation costs.
    for z in np.geomspace(1e-14, 1e12, 81):
        p = z/(1+z)
        tv = .5*(abs(1-p-exp(-p))+abs(p-p*exp(-p))+1-(1+p)*exp(-p))
        assert tv <= p*p+1e-14
        assert 0 <= max(z-np.log1p(z), 0) <= 2*z**1.1
        assert abs(np.log1p(z)-p) <= 2*z**1.1
        assert p*p <= z**1.1
    return cstar, pair(pi), pair(pi/2)


if __name__ == "__main__":
    print("HV9,13 mirror patterns", check_cubes())
    print("HV14-16 colours, components, large components", check_contours())
    print("finite graph shift ratios", [round(z, 8) for z in check_sparse_model()])
    print("HV17,20-21 quaternion cubes", check_sphere())
    print("HV1-3,26-32 nonabelian transfer tests", check_transfer())
    print("HV36-39 heat times and cochain symbols", check_heat())
    low, high = corner_bounds()
    print("HV41-44 exact corner bounds (decimal display)", float(low), float(high))
    print("HV44 correlation factors", (1-4*float(low)**2)**(-1.5),
          (1-4*float(high)**2)**(-1.5))
    print("HV48-52 corners, increments, cube colourings", check_swap())
    print("AC31, Maxwell pair J(pi), J(pi/2)", check_controls())
    print("maximum scaled equality residual", "%.3g" % ERROR)
    print("HV158 checks passed. Finite tests only.")


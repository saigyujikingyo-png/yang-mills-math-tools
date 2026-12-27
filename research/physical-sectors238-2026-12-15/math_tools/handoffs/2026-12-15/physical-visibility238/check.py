"""Offline checks of the DVY finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.environ.get('VERIFIED_CORE', here.parents[3] / 'VerifiedCore'))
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
    results = re.findall(r"'Visibility238\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Visibility238\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 28
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

rng = np.random.default_rng(238042)
records = {}
word_bounds = []
DICTIONARY = [(), (0,), (1,0), (2,0), (3,0), (4,0), (1,2,0),
             (2,1,0), (0,3,0), (0,1,2,3,0), (1,0,3,0,2,0)]


def check(tag, err, tol=2e-10):
    value = float(np.max(np.abs(err)))
    assert np.isfinite(value) and value <= tol, (tag, value)
    count, error = records.get(tag, (0, 0.))
    records[tag] = count + np.asarray(err).size, max(value, error)


def at_most(tag, left, right, tol=2e-10):
    check(tag, np.maximum(np.asarray(left) - right, 0.), tol)


def exact_moments():
    count = 0
    for t in [F(1, k) for k in (6, 7, 10, 25, 300, 10000)]:
        dc = 25*t/(4+5*t)
        for d in [F(i, 90) for i in range(1, 91)] + [dc, dc/2, (dc+1)/2]:
            m, v = d/5, d/25
            a0 = (m-v)/(1-m)
            upper_mass = (m-a0)/(1-a0)
            lower_law = [(0,1-d),(F(1,5),d)]
            upper_law = [(a0,1-upper_mass),(1,upper_mass)]
            for law in (lower_law,upper_law):
                assert all(0 <= x <= 1 and 0 <= p <= 1 for x,p in law)
                assert [sum(p*x**j for x,p in law) for j in range(3)] == [1,m,v]
            for power in (2,4,10):
                assert sum(p*(1-(1-x)**power) for x,p in lower_law) == d*(1-F(4,5)**power)
                assert sum(p*(1-(1-x)**power) for x,p in upper_law) == 1-(1-m)*(1-a0)**(power-1)
            endpoint = (v-m*t)/(1-t)
            if d <= dc:
                optimum = endpoint
            else:
                optimum = (m-t)**2/(v-2*t*m+t*t)
                assert optimum >= endpoint
            assert 0 < optimum <= min(F(1), m/t)
            for a in [t-F(1, 10**i) for i in (10, 12, 14)]:
                if d < dc:
                    q, r = (m-v)/(a*(1-a)), (v-a*m)/(1-a)
                    law = [(0, 1-q-r), (a, q), (1, r)]
                else:
                    b = (v-a*m)/(m-a)
                    q = (m-a)/(b-a)
                    law = [(a, 1-q), (b, q)]
                assert all(0 <= x <= 1 and 0 <= p <= 1 for x, p in law)
                assert [sum(p*x**i for x, p in law) for i in range(3)] == [1, m, v]
                tail = sum(p for x, p in law if x >= t)
                assert optimum <= tail <= optimum + F(1, 10**7)
                count += 1
    print("DVY14 rational extremizing laws", count)


def group_kernel(labels, mass):
    labels = np.asarray(labels)
    same = (labels[:, None, :] == labels[None, :, :]).all(axis=2)
    rows = same*mass[None, :]
    return rows / rows.sum(axis=1, keepdims=True)


def conditional_max(transition, observations):
    """Exact tail integral of the maximum on a finite Markov path, one row per start."""
    levels = np.unique(np.r_[0., np.ravel(observations)])
    upper = levels[1:]
    no_hit = np.ones((len(transition), len(upper)))
    for values in reversed(observations):
        no_hit = transition @ (no_hit * (values[:, None] < upper))
    return (1-no_hit) @ np.diff(levels)


def table_trial(table, n=4):
    root = np.array(list(product((0, 1), repeat=3)))
    pi = np.asarray(table, dtype=float).reshape(-1).copy()
    pi /= pi.sum()
    pair = np.array(list(product(range(8), repeat=2)))
    data = root[pair].reshape(64, 6)
    mu = pi[pair[:, 0]]*pi[pair[:, 1]]
    one = np.ones(64)
    swap = np.ravel_multi_index(data[:, [0, 4, 2, 3, 1, 5]].T, (2,)*6)
    zeta = data[:, [0, 1, 3, 4]]
    average = group_kernel(zeta, mu)
    pxy = pi.reshape(2, 2, 2).sum(-1)
    density = (pxy[zeta[:, 0], zeta[:, 1]] * pxy[zeta[:, 2], zeta[:, 3]])
    ratio = density[swap]/density
    b = ratio/(1+ratio)
    u = (1-b[:, None])*average - b[:, None]*average[swap]
    heat = []
    for c in range(4):
        keep = [i for i in range(6) if i % 3 != c]
        heat.append(group_kernel(data[:, keep], mu))
    l = (sum(heat)+u)/5
    k = (sum(heat)+(1-b[:, None])*average+b[:, None]*average[swap])/5
    # Draw a fresh sign even on equal layouts. K records the unsigned motion.
    lifted = np.block([[k+l, k-l], [k-l, k+l]])/2
    mu2 = np.tile(mu, 2)/2
    for op in heat+[u]:
        check("orthogonal projection", op @ op-op)
        check("weighted adjoint", mu[:, None]*op - op.T*mu[None, :])
    at_most("nonnegative lift", 0., lifted)
    check("lift unit rows", lifted.sum(axis=1)-1)
    check("lift detailed balance", mu2[:, None]*lifted - lifted.T*mu2)
    check("swap fair ties", b[swap == np.arange(64)]-.5)
    d = 2*mu @ b
    check("static mass", [d-mu @ (one-u @ one)**2, d-4*mu @ (b*(1-b))])
    sym = np.sqrt(mu[:, None]/mu[None, :])*l
    lam, vec = np.linalg.eigh(sym)
    at_most("spectrum", 0., lam)
    at_most("spectrum", lam, 1.)
    spec = (vec.T @ np.sqrt(mu))**2
    x = 1-lam
    check("moments", [spec @ x-d/5, spec @ (x*x)-d/25])
    message = one.copy()
    signs = np.r_[one, -one]
    signed = signs.copy()
    a_static = b.reshape(8, 8) @ pi
    info = np.log(pxy / np.outer(pxy.sum(1), pxy.sum(0)))
    info = np.repeat(info.ravel(), 2)
    at_most("static Jensen", a_static, 1/(1+np.exp(info)))
    check("cross ratio identity", ratio.reshape(8, 8) @ pi-np.exp(-info))
    control = np.maximum(0., -np.log(ratio.reshape(8, 8)))
    entropy_floor = np.exp(-control) @ pi / 2
    at_most("DVY20 optimal floor", entropy_floor, a_static)
    at_most("DVY20 half factor", a_static, 2*entropy_floor)
    h_all, d_path = [], []
    corners = [(a_static, 2)]
    for j in range(1, 2*n+1):
        c = (1-u @ message)/2
        check("first orientation", c+c[swap]-1.)
        message = l @ message
        signed = lifted @ signed
        check("lifted signed powers", signed-signs*np.tile(message, 2))
        h = (one-message)/2
        at_most("first step", c/5, h)
        corners.append((h.reshape(8, 8) @ pi, 10))
        if j % 2 == 0:
            at_most("odd horizon", h_all[-1], 1.25*h)
        h_all.append(h)
        if j <= n:
            d_path.append(1-message**2)
            check("two returns", 4*h*(1-h)-d_path[-1])
            klift = np.linalg.matrix_power(lifted, j)
            p = (one[:, None]-np.r_[message, -message][None, :])/2
            check("palindrome", (klift[:64]*p).sum(axis=1) -
                  (one-np.linalg.matrix_power(l, 2*j) @ one)/2)
    delta = 1-mu @ message
    g = sum(mu @ ((one-2*b)-op @ (one-2*b))**2 for op in heat)
    check("DVY15a third moment", spec @ (x*(1-5*x)**2)-g/5)
    a0 = (d/5 - d/25)/(1-d/5)
    for m in (2, 3, 4, 7, 11, 30, 101):
        moment_loss = 1-spec @ lam**m
        lower = d*(1-.8**m)
        gap = g/125*sum((j-1)*.8**(j-2) for j in range(2,m))
        upper = 1-(1-d/5)*(1-a0)**(m-1)
        at_most("DVY15 Jensen", lower, moment_loss)
        at_most("DVY15 Jensen", moment_loss, upper)
        at_most("DVY15a gap", lower+gap, moment_loss)
    words_trial(heat, u, mu, pi, pair, n, d, x, spec)
    f = np.maximum.reduce([b, *h_all, conditional_max(k, d_path)])
    check("pair symmetry", f.reshape(8, 8)-f.reshape(8, 8).T)
    gamma = f.reshape(8, 8) @ pi
    check("equilibrium defect", mu @ d_path[-1]-delta)
    at_most("DVY8", delta, pi @ gamma)
    at_most("DVY8", pi @ (gamma**2), mu @ (f**2))
    at_most("DVY8", mu @ (f**2), 145.25*delta)
    for mark in [np.ones(8), 1.-root[:, 0], root[:, 0].astype(float)]:
        h0 = mark[pair[:, 0]]
        y0 = signs*np.tile(h0, 2)
        seq = [np.linalg.matrix_power(lifted, j) @ y0 for j in range(1, n+1)]
        loss = mu @ (h0*(h0-np.linalg.matrix_power(l, 2*n) @ h0))
        check("reverse variance", mu2 @ (y0**2-seq[-1]**2)-loss)
        reverse_max = np.zeros_like(y0)
        for a0 in np.unique(y0):
            selected = y0 == a0
            maximum = conditional_max(lifted, [(v-a0)**2 for v in seq])
            reverse_max[selected] = maximum[selected]
        at_most("Doob L2", mu2 @ reverse_max, 9*loss)
        at_most("DVY7", pi @ (mark*gamma**2), mu @ (h0*f**2))
        at_most("DVY7", mu @ (h0*f**2), 145.25*loss)
    for tau in np.unique(gamma):
        passed = (gamma <= tau).astype(float)
        at_most("DVY13", delta, (1-pi @ passed)**2 + 2*pi @ (passed*gamma))
        passed = (a_static <= tau).astype(float)
        at_most("DVY13 static", d, (1-pi @ passed)**2 + 8*pi @ (passed*a_static))
    for t in (1e-6, .003, .017, .031, .06, .15, .199):
        tail = spec[x >= t].sum()
        lower_tail = ((d/25-t*d/5)/(1-t) if d <= 25*t/(4+5*t) else
             (d/5-t)**2/(d/25-2*t*d/5+t*t))
        at_most("DVY14", lower_tail, tail)
        at_most("DVY14", tail, d/(5*t))
        at_most("DVY15", [d/5, (1-(1-t)**(2*n))*lower_tail], delta)
        at_most("DVY15", delta, 2*n*d/5)
        at_most("DVY15", 1-tail, (1-d)/(1-5*t)**2)
        at_most("DVY15a", 1-tail, (1-d-g/5)/((1-t)*(1-5*t)**2))
    for a, factor in corners:
        for t in np.unique(info):
            for threshold in np.unique(a):
                pr = pi[(info <= t) & (a <= threshold)].sum()
                at_most("DVY25", pr**3, factor*math.exp(2*t)*threshold)
    return d, delta, pi @ gamma, gamma.min(), gamma.max()


def words_trial(heat, u, mu, pi, pair, n, d, x, spec):
    one = np.ones(len(mu))
    # Small preselected dictionary with finite heat budgets.
    steps = [u, *heat]
    words = DICTIONARY
    def apply(w, z):
        for j in reversed(w):
            z = steps[j] @ z
        return z
    values = np.array([apply(w, one) for w in words])
    gram = (values*mu) @ values.T
    at_most("DVY32 PSD", 0., np.linalg.eigvalsh(gram))
    check("DVY32 reverse product", np.array([
        gram[i,j]-mu @ apply(w[::-1]+v,one)
        for i,w in enumerate(words) for j,v in enumerate(words)]))
    # Exact simplex minimum restricted to each of the dictionary edges.
    trials = list(np.eye(len(words)))
    for i in range(len(words)):
        for j in range(i):
            basis = np.eye(len(words))
            gap = gram[i,i]+gram[j,j]-2*gram[i,j]
            t = np.clip((gram[j,j]-gram[i,j])/gap, 0., 1.) if gap > 1e-15 else .5
            trials.extend([t*basis[i]+(1-t)*basis[j], 1.3*basis[i]-.3*basis[j]])
    h = (pair[:,0] < 4).astype(float)
    f = u @ h
    budget = n*sum(mu @ (f-p @ f)**2 for p in heat)
    r = 2*math.sqrt(mu @ (h-f)**2)+math.sqrt(budget)
    for word in words:
        trial = apply(word, f)
        at_most("DVY33", mu @ (f-trial)**2, budget)
        at_most("DVY33", mu @ (h-apply(word,h))**2, r*r)
    # Convex simplex optimization with a tangent lower certificate.
    coeff = np.eye(len(words))[np.argmin(np.diag(gram))]
    for _ in range(500):
        values0 = gram @ coeff
        j = np.argmin(values0)
        value = coeff @ values0
        gap = value - values0[j]
        if gap < 1e-13:
            break
        step = np.clip(gap/(gram[j, j]-2*values0[j]+value), 0., 1.)
        coeff = (1-step)*coeff + step*np.eye(len(words))[j]
    values0 = gram @ coeff
    value = coeff @ values0
    vertex = np.min(np.diag(gram))
    lower = max(0., 2*values0.min()-value)
    at_most("DVY32 mixture", value, vertex)
    word_bounds.append((vertex-value, lower, value, vertex))
    trials.append(coeff)
    for coeff in trials:
        k0 = np.abs(coeff).sum()
        check("DVY32 mass", coeff.sum()-1)
        v = coeff @ values
        rho = coeff @ gram @ coeff
        check("DVY32 quadratic", rho-mu @ v**2)
        read = np.maximum(1-v**2,0)
        gamma = read.reshape(8,8) @ pi
        at_most("DVY34", 1-rho, pi @ gamma)
        at_most("DVY35", pi[:4] @ gamma[:4]**2, 16*k0*k0*r*r)
        for t in (.00001,.002,.03):
            at_most("DVY36", math.sqrt(spec[x<t].sum()),
                    math.sqrt(max(0.,rho))+k0*math.sqrt(5*(2*n+1)*t))
        at_most("DVY37", 1-rho, 4*k0*(n+1)*d)


def rational_word_mix():
    """Independent direct conditional sums. No transition matrices or eigensolver."""
    weights = [16539390, 22206426, 8855554, 1577576, 12584004, 1930415, 35426857, 879778]
    states = list(product((0, 1), repeat=6))
    def index(row):
        return 4*row[0]+2*row[1]+row[2]
    mass = {s: weights[index(s)]*weights[index(s[3:])] for s in states}
    def apply(step, z):
        if step == 4:
            return z
        keep = {0: (0,1,3,4), 1: (1,2,4,5), 2: (0,2,3,5), 3: (0,1,3,4)}[step]
        keys = {s: tuple(s[i] for i in keep) for s in states}
        denominator, numerator = {}, {}
        for s in states:
            key = keys[s]
            denominator[key] = denominator.get(key,0)+mass[s]
            numerator[key] = numerator.get(key,F(0))+mass[s]*z[s]
        out = {}
        for s in states:
            key = keys[s]
            if step:
                out[s] = numerator[key]/denominator[key]
            else:
                a,b,c,d = key
                back = (a,d,c,b)
                out[s] = ((numerator[key]-numerator[back])/
                          (denominator[key]+denominator[back]))
        return out
    vectors = []
    for w in DICTIONARY:
        z = dict.fromkeys(states,F(1))
        for c in reversed(w):
            z = apply(c,z)
        vectors.append(z)
    gram = [[sum(mass[s]*x[s]*y[s] for s in states)/sum(mass.values())
             for y in vectors] for x in vectors]
    size = len(gram)
    best_vertex = min(gram[i][i] for i in range(size))
    for i in range(size):
        for j in range(i):
            curvature = gram[i][i]+gram[j][j]-2*gram[i][j]
            if not curvature:
                continue
            w = (gram[j][j]-gram[i][j])/curvature
            if not 0 < w < 1:
                continue
            gradient = [w*gram[i][a]+(1-w)*gram[j][a] for a in range(size)]
            val = w*gradient[i]+(1-w)*gradient[j]
            if min(gradient) == val and val < best_vertex:
                assert F(16296,10**6) < val < F(16297,10**6)
                assert F(19228,10**6) < best_vertex < F(19229,10**6)
                print("DVY32 exact optimizer", i, j, float(w), float(val), float(best_vertex))
                return
    raise AssertionError("No minimizing pair certified")


def stopping_example():
    for n in (10**3, 10**5, 10**7):
        e = 1/n
        ever = ((1-e)*(1-(1-e/5)**n)+e*(1-(1-(1-e)/5)**n))
        deficit = 4*e*(1-e)*(1-.8**(2*n))
        assert ever > .18 and deficit < 4/n
    print("First flip vs fixed defect at 10^7", ever, deficit)


def words():
    s = np.array([[.71, .29], [.29, .71]])
    lengths = [2, 3]
    # Each survival score reads a path, including overlapping adjacent tests.
    def score(i, letters):
        p = np.array([[.62, .96], [.73, .53]])
        q = np.array([[.71, .58], [.86, .87]])
        v = p[letters[0], letters[1]]*q[letters[1], letters[2]]
        if i:
            v *= q[letters[2], letters[3]]*p[letters[1], letters[2]]
        return v
    mats = []
    for i, h in enumerate(lengths):
        t = np.zeros((2, 2))
        for letters in product(range(2), repeat=h+1):
            t[letters[0], letters[-1]] += score(i, letters)*math.prod(
                s[x, y] for x, y in zip(letters, letters[1:]))
        mats.append(t)
        at_most("path kernel", t, np.linalg.matrix_power(s, h))
    q = np.array((.38, .62))
    mix = sum(w*(t+t.T)/2 for w, t in zip(q, mats))
    f = np.sqrt([.32, .68])
    budget = max((1-f @ t @ f)/h for t, h in zip(mats, lengths))
    for m in (1, 2):
        total = 0.
        for word in product(range(4), repeat=2*m):
            width = sum(lengths[c//2] for c in word)
            states = np.arange(2**width)
            bits = (states[None, :] >> np.arange(width)[:, None]) & 1
            paths = np.vstack((bits, bits[:1]))
            weights = s[paths[:-1], paths[1:]].prod(axis=0)
            check("ordinary trace", weights.sum()-np.linalg.matrix_power(s, width).trace())
            weight = 1.
            op = np.eye(2)
            j = 0
            for c in word:
                i, flip = divmod(c, 2)
                h = lengths[i]
                labels = paths[j:j+h+1]
                weights *= score(i, labels[::-1] if flip else labels)
                op = op @ (mats[i].T if flip else mats[i])
                weight *= q[i]/2
                j += h
            check("word reversal", weights.sum()-op.trace())
            total += weight*weights.sum()
        check("DVY12", total-np.linalg.matrix_power(mix, 2*m).trace())
        at_most("DVY12", max(0, 1-budget*(q @ lengths))**(2*m), total)

def quat_mul(q, p):
    w, x, y, z = q
    a, b, c, d = p
    return np.array([w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
                     w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a])


def haar():
    x = rng.normal(size=4)
    return x / np.linalg.norm(x)


def add(v, i, step=1):
    return tuple(z+step*(j == i) for j, z in enumerate(v))


def face(v, i, j):
    return ((v, i, 1), (add(v, i), j, 1), (add(v, j), i, -1), (v, j, -1))


def quaternion_wilson():
    # Actual Wilson six-face star in 4D. Integrate only its y-edge.
    v = (0, 1, 0, 0)
    y = 2
    star = []
    for j in (0, 1, 3):
        for w in (v, add(v, j, -1)):
            star.append(face(w, min(y, j), max(y, j)))
    left, right = (add(v, 1, -1), y), (add(v, 1), y)
    data = {(w, i): None for f in star for w, i, _ in f}
    assert len(data) == 19
    assert sum(any((w, i) == left for w, i, _ in f) for f in star) == 1
    assert sum(any((w, i) == right for w, i, _ in f) for f in star) == 1
    basis = np.eye(4)
    conj = np.array([1, -1, -1, -1])
    def action(u):
        data[v, y] = u
        val = 0.
        for f in star:
            q = basis[0]
            for w, i, sign in f:
                g = data[w, i]
                q = quat_mul(q, g if sign == 1 else g*conj)
            val += q[0]
        return val
    nodes, weights = np.polynomial.legendre.leggauss(20)
    nodes, weights = (nodes+1)/2, weights/2
    gauss_weights = np.outer(weights, weights)
    def partition(h):
        # Z(q) = sum q^j/(j! (j+1)!), q = |h|^2/4 by Haar on S^3.
        q = (h*h).sum(axis=-1)/4
        term = np.ones_like(q)
        z, dz, ddz = term.copy(), term/2, term/6
        for j in range(1, 90):
            term *= q/(j*(j+1))
            z += term
            dz += term/(j+2)
            ddz += term/((j+2)*(j+3))
        return np.log(z), dz/z, ddz/z-(dz/z)**2
    examples = []
    for beta in (.01, .05, .3, .8, 1.4, 2.1):
        for _ in range(6):
            for key in data:
                data[key] = haar()
            xs, ys = (haar(), haar()), (haar(), haar())
            hs = np.empty((2, 2, 4))
            for i, j in product(range(2), repeat=2):
                data[left], data[right] = xs[i], ys[j]
                hs[i, j] = beta*np.array([action(q) for q in basis])
                g = haar()
                check("SU2 linear edge", hs[i, j] @ g-beta*action(g))
            hx, hy = hs[1, 0]-hs[0, 0], hs[0, 1]-hs[0, 0]
            check("SU2 endpoint split", hs[0, 0]+hx+hy-hs[1, 1])
            logz = partition(hs)[0]
            direct = logz[0, 0]+logz[1, 1]-logz[0, 1]-logz[1, 0]
            tilted = hs[0, 0]+nodes[:, None, None]*hx+nodes[None, :, None]*hy
            _, first, second = partition(tilted)
            covariance = first*(hx @ hy)/2 + second*(tilted @ hx)*(tilted @ hy)/4
            check("SU2 DVY18 covariance", direct-np.sum(gauss_weights*covariance))
            at_most("SU2 DVY22", abs(direct), 4*beta)
            examples.append(direct)
    assert min(examples) < -.05 and max(examples) > .05
    print("SU2 conditional Haar log cross-ratio range", min(examples), max(examples))


def geometry():
    # All positive face locations modulo y,z translations, in three geometries.
    total = 0
    for k, d, h, s, a, b in ((16, 11, 2, 1, 14, 18),
                              (28, 19, 4, 2, 24, 32),
                              (32, 23, 5, 1, 27, 37)):
        assert 4*h+2 < d and 1 <= s <= h//2
        c, e = a-3*h, b+3*h
        def category(w, i):
            t, x = (w[0]+2*k) % (4*k)-2*k, w[1] % (4*k)
            residual = (t == 0 and
                        ((i == 1 and 0 <= x < 2*k and not (a <= x < b)) or
                         (i in (2, 3) and 0 <= x <= 2*k and not (a < x < b))))
            if residual or t == -d-1 or (t == d+1 and i != 0):
                return "B"
            if abs(t) > d:
                return "A"
            for j, center in enumerate((c, e)):
                if ((i == 1 and center-s <= x < center+s) or
                    (i != 1 and center-s < x < center+s)):
                    return "UV"[j]
            if c+s <= x < e-s or (i != 1 and x == e-s):
                return "Y"
            return "X"
        for t, x in product(range(4*k), repeat=2):
            for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                f = face((t, x, 0, 0), i, j)
                labels = [category(w, p) for w, p, _ in f]
                lset = set(labels)
                if lset & set("XYUV"):
                    assert "A" not in lset
                assert not ({"X", "Y"} <= lset or {"U", "V"} <= lset)
                if lset & set("UV") and lset & set("XY"):
                    for (w, p, _), tag in zip(f, labels):
                        if tag in ("X", "Y"):
                            assert p != 1 and w[1] in (c-s, c+s, e-s, e+s)
                total += 1
    print("Wilson faces modulo transverse translations", total)


def entropy_checks():
    for n in (5, 8, 16, 24):
        p = rng.dirichlet(np.ones(n), size=90)
        q = rng.dirichlet(np.ones(n), size=90)
        event = rng.random((90, n)) < .42
        event[:, 0], event[:, -1] = True, False
        log_ratio = np.log(q/p)
        kl = np.sum(q*log_ratio, axis=1)
        success = np.sum(p*event, axis=1)
        eta = np.sum(q*event, axis=1)
        at_most("DVY17 entropy", np.exp(-(kl+math.log(2))/eta), success)
        qcond = p*event/success[:, None]
        check("DVY17 conditional tilt", np.sum(qcond*(-np.log(success))[:, None], axis=1)
              + np.log(success))
        for b in (-1., .2, 1., 2.):
            at_most("DVY17 threshold", math.exp(-b)*np.sum(q*event*(log_ratio <= b),
                                                          axis=1), success)


def main():
    exact_moments()
    rational_word_mix()
    samples = [np.ones(8), [30, 1, 2, 3, 1, 1, 4, 7],
               [30000, 1, 1, 2, 1, 2, 1000, 1]]
    samples.extend(np.exp(rng.uniform(-2., 2., size=(12, 8))))
    rows = [table_trial(tab) for tab in samples]
    print("Example static D, power loss, mean/min/max root score", rows[1])
    assert max(z[-1]-z[-2] for z in rows) > .05
    print("Best word mixture improvement, lower, upper, best vertex", max(word_bounds))
    stopping_example()
    words()
    quaternion_wilson()
    geometry()
    entropy_checks()
    for tag, (n, diff) in sorted(records.items()):
        print(f"{tag:<27s} {n:8d} {diff:.3g}")
    print("DVY finite checks", sum(n for n, _ in records.values()),
          "max error", max(e for _, e in records.values()))
    if '--lean' in sys.argv:
        lean()


if __name__ == '__main__':
    main()

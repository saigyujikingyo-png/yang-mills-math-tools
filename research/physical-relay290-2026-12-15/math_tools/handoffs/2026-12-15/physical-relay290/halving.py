"""Independent finite checks. Run with OPENBLAS_NUM_THREADS=1 python3 -IB."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod

import numpy as np


rng = np.random.default_rng(290289)
largest = 0.0


def equal(x, y):
    global largest
    error = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
    largest = max(error, largest)
    assert error < 2e-10, (error, x, y)


def below(x, y):
    assert np.all(x <= y + 2e-11 * np.maximum(1, np.abs(y))), (x, y)


def cyclic_ratios():
    """AR3. Three actual slices, the two references have unequal lengths."""
    count = 0
    for m in (2, 4, 8):
        k = 2*m
        maps = [np.arange(k) ^ i for i in range(m)]
        for _ in range(4):
            Z = rng.uniform(.2, 2.5, (k, k))
            R = Z @ Z.T
            D = sum(R[np.ix_(g, g)] for g in maps)
            W = np.eye(k) + .18*D/np.linalg.norm(D, 2)
            W *= rng.uniform(.9, 1.15)

            @lru_cache(None)
            def power(n):
                return np.linalg.matrix_power(W, n)

            def trace(n):
                return np.trace(power(n))

            for T, unit, t, w in ((19, 9, 3, 2), (17, 8, 3, 1), (22, 13, 5, 2)):
                A, B, C = power(t), power(T-t), power(unit-t)
                p, q, h = A*B/trace(T), A*C/trace(unit), A*A/trace(2*t)
                pp = sum(p[:, g] for g in maps)/m
                qq = sum(q[:, g] for g in maps)/m
                D_short = np.log(p/h)
                D_loops = np.log(pp/qq)
                D_first = np.log(trace(2*w)*power(T-w)/(trace(T)*power(w)))
                joint = np.einsum('xy,yz,zx->xyz', power(w), power(t-w), B)/trace(T)
                equal(joint.sum(axis=1), p)
                equal((joint*np.exp(D_first[:, :, None]-D_short[:, None, :])).sum(),
                      trace(2*w)*trace(T+2*t-2*w)/(trace(2*t)*trace(T)))
                bound = .5*m*(trace(2*t)/trace(unit))**.5*(1+trace(T+unit-2*t)/trace(T))
                before_avg = (trace(2*t)/trace(unit))**.5*sum(
                    A[:, g]+C[:, g] for g in maps)/(2*A)
                below(np.exp((D_short-D_loops)/2), before_avg)
                below((p*before_avg).sum(), bound)
                equal((p*np.exp(D_loops-np.log(p/q))).sum(), 1.)
                for g in maps:
                    equal((p*C[:, g]/A).sum(), np.trace(power(T+unit-2*t)[:, g])/trace(T))
                count += 1
    print("AR3 unequal periods and orbit means", count)


def arc_checks():
    """AR8, AR9 without exact projection, and several uneven priors."""
    slices = frames = 0
    for k in (3, 4, 6, 11):
        for a in (3, 4, 5):
            for scale in (.002, .015, .04):
                Z = rng.lognormal(0, .9, (k, k))
                H = Z @ Z.T
                W = np.eye(k) + scale*H/np.linalg.norm(H, 2)
                W *= rng.uniform(.995, 1.005)
                colour = np.triu(rng.integers(k, size=(k, k)), 1)
                colour += colour.T
                np.fill_diagonal(colour, np.arange(k))

                @lru_cache(None)
                def power(n):
                    return np.linalg.matrix_power(W, n)

                Wa, r = power(a), 4
                A, C = power(r*a), power(r*a+3)
                Gs, eig, errors, kernel, losses = [], [], [], [], []
                for i in range(k):
                    mask = colour == i
                    Q = Wa*mask
                    roots, vectors = np.linalg.eigh(Q)
                    rho = roots[-1]
                    g = np.abs(vectors[:, -1])
                    equal(Q @ g, rho*g)
                    G = np.outer(g, g)
                    d = np.linalg.norm(Q-rho*G)
                    alpha = abs(1-rho) + np.linalg.norm((Wa-Q) @ g)
                    for v in range(a+1):
                        inside = np.einsum('xk,ky,xy->k', power(v), power(a-v), mask*G)/rho
                        cover = (power(v) @ g)*(power(a-v) @ g)/rho
                        equal(inside.sum(), 1.)
                        below(inside, cover)
                        equal(cover.sum()-1., (g @ (Wa-Q) @ g)/rho)
                        below(np.linalg.norm(power(v) @ g-g), alpha)
                        below(np.abs(inside-g*g).sum(),
                              ((3+alpha)*alpha+abs(1-rho))/rho)
                        slices += 1
                    Qr = np.linalg.matrix_power(Q, r)
                    loss = (Qr*np.maximum(0., rho**(-r)*G-C)).sum()
                    error = abs(1-rho**(2*r)) + np.linalg.norm(Qr)*d**r
                    below(loss, error + (Qr*np.abs(A-C)).sum())
                    Gs.append(G)
                    eig.append(rho**r)
                    errors.append((error, d**r))
                    kernel.append(Qr)
                    losses.append(loss)
                for prior in (np.ones(k), rng.lognormal(0., 2., k), np.eye(k)[0]):
                    prior = prior/prior.sum()
                    error, tail = prior @ np.array(errors)
                    lhs = np.linalg.norm(sum(p*q for p, q in zip(prior, kernel)))
                    frame = np.linalg.norm(sum(Gs), 2)*np.linalg.norm(prior*eig)+tail
                    below(lhs, frame)
                    below(prior @ losses, error+np.linalg.norm(A-C)*frame)
                    frames += 1
    print("AR8 weighted bounds", frames, "AR9 interior slices", slices)


def cuts():
    """Telescope the signed terms before truncation, with exact mass ratios."""
    # Label at 0, two end-slice digits at 1 and 2, middle digits at 3..8.
    rows = {}
    for label in range(3):
        for bits in product(range(2), repeat=8):
            w = 2 + (bits[0] + 2*bits[1] + label) % 3
            w *= 1 + 9*(sum(bits[2:]) % 3 == label)
            rows[(label,)+bits] = (label+1)*w

    def project(x, s):
        return tuple(x[i] for i in s)

    @lru_cache(None)
    def marginal(s):
        c = Counter()
        for x, w in rows.items():
            c[project(x, s)] += w
        return c

    def mass(x, s):
        s = tuple(sorted(s))
        return marginal(s)[project(x, s)]

    def ratio(a, b, given=()):
        return Fraction(mass(x, a+b+given)*mass(x, given),
                        mass(x, a+given)*mass(x, b+given))

    I, F, whole = (0,), (1, 2), (3, 4, 5, 6, 7, 8)
    tests = 0
    for x in rows:
        for d in (1, 2, 3):
            mother, terms, product_ratio = whole, [], Fraction(1)
            for j in range(d):
                A = (3+j,)
                B = (8-j,)
                C = tuple(k for k in mother if k not in A+B)
                terms.append(A+C)
                assert set(mother) == set(A+B+C)
                for V in (A+B+C, C, A+C, B+C):
                    assert ratio(F, V) == ratio(I, V)/ratio(I, V, F)
                lhs = ratio(A, B, C+F)/ratio(A, B, C)
                rhs = ratio(F, A+B+C)*ratio(F, C)/ratio(F, A+C)/ratio(F, B+C)
                assert lhs == rhs
                product_ratio *= ratio(I, mother)/ratio(I, A+C)/ratio(I, B+C)
                mother = B+C
            assert product_ratio == ratio(I, whole)/prod(ratio(I, v) for v in terms+[mother])
            tests += 1
    print("AR11 exact signed telescopes", tests)


def gap_information():
    """AR16--19 on two complete time arms, positive paths, indefinite residual."""
    tests = negative = angular = 0

    def information(p):
        ref = np.outer(p.sum(axis=1), p.sum(axis=0))
        i = np.zeros_like(p)
        positive = p > 0.
        i[positive] = np.log(p[positive]/ref[positive])
        return i

    for k in (3, 5, 8, 11):
        for _ in range(8):
            B = rng.lognormal(0, 1.2, (k, k))
            W = B @ B.T
            W = np.eye(k)+rng.uniform(.02, .5)*W/np.linalg.norm(W, 2)
            norm = np.linalg.norm(W, 2)
            U = W/norm

            def wp(n):
                return np.linalg.matrix_power(W, n)

            labels = np.triu(rng.integers(k, size=(k, k)), 1)
            labels += labels.T
            np.fill_diagonal(labels, np.arange(k))
            for retained in (k, k-1):
                blocks = [np.linalg.matrix_power(W*(labels == j), 4) for j in range(retained)]
                D = wp(4) - sum(blocks)
                assert D.min() >= -1e-12
                negative += int(np.linalg.eigvalsh(D).min() < -1e-7)
                tiny = np.trace(wp(8))-sum(np.trace(Q @ Q) for Q in blocks)
                below(np.linalg.norm(D)**2, tiny)
                for g, r, v in ((2, 3, 17), (0, 3, 14), (3, 0, 16)):
                    b = g+4+r
                    # Actual cyclic law of the two closed arms, projected to endpoints.
                    G, R, front, tail = wp(g), wp(r), wp(4), wp(v-b)
                    q = np.einsum("ij,jk,kl,li->ijkl", G, front, R, tail)/np.trace(wp(v))
                    q = q.reshape(k*k, k*k)
                    equal(q.sum(), 1.)
                    f, s = np.diag(front)**.5, np.diag(tail)**.5
                    left = (G*np.outer(s, f)).ravel()
                    right = (R*np.outer(f, s)).ravel()
                    multiplier = norm**(g+r)*np.trace(front)*np.trace(tail)/np.trace(wp(v))
                    below(q, multiplier*np.outer(left/left.sum(), right/right.sum()))
                    density = information(q)
                    below((q*np.abs(density-np.clip(density, 0, np.log(multiplier)))).sum(), 3)

                    # Replace just the four intervening steps in the open law.
                    h = rng.lognormal(0, 2, k)
                    h /= np.linalg.norm(h)
                    left, right = np.linalg.matrix_power(U, g), np.linalg.matrix_power(U, r)
                    phi, psi = left @ h, right @ h
                    opened = np.einsum('i,ij,jk,kl,l->ijkl', h, left, D/norm**4, right, h)
                    endpoints = np.outer(phi, psi)*D/norm**4
                    equal(opened.sum(axis=(0, 3)), endpoints)
                    alpha = endpoints.sum()
                    assert alpha > 0
                    p = endpoints/alpha
                    ref = np.outer(phi**2, psi**2)
                    ref /= ref.sum()
                    chi = (p*p/ref).sum()
                    mi = (p*information(p)).sum()
                    arms = opened.reshape(k*k, k*k)/alpha
                    equal(mi, (arms*information(arms)).sum())
                    below(mi, np.log(chi))
                    below(chi, tiny/alpha**2)
                    tests += 1

                # A projected record that coarsens both arms separately.
                stochastic = rng.uniform(.1, 1, (k*k, 3))
                stochastic /= stochastic.sum(axis=1, keepdims=True)
                compressed = stochastic.T @ arms @ stochastic
                below((compressed*information(compressed)).sum(), mi)
                angular += 1
    assert negative > 0
    print("AR16-19 arm and residual tests", tests, "negative roots", negative,
          "local projections", angular)


def ct11():
    """Order can recur for two deleted labels. Check the exact refresh bound."""
    n = 12
    g = (2, 2, 1)
    W = tuple(tuple(27*(i == j)+g[i]*g[j] for j in range(3)) for i in range(3))
    z = both = 0
    for x in product(range(3), repeat=n):
        pairs = tuple(zip(x, x[1:]+(x[0],)))
        mass = prod(W[i][j] for i, j in pairs)
        z += mass
        word = bytes(min(i, j) for i, j in pairs)
        for start in (0, 6):
            segment = word[start:start+6]
            first = segment.find(bytes((0, 0)))
            if first < 0 or segment.find(bytes((1, 1)), first+2) < 0:
                break
        else:
            both += mass
    assert z == 2*27**n + 36**n
    assert 36**n <= both*16**4
    assert both <= 36**n - 27**n
    print("CT11 two deleted labels", 3**n, "circles, witness mass", round(both/z, 8))

    # On 3 odd residues, midpoint modulo 3 gives a matching plus one loop.
    l = 6
    W = 9*np.eye(3, dtype=object)+np.ones((3, 3), dtype=object)
    colour = np.fromfunction(lambda i, j: (2*(i+j)) % 3, (3, 3), dtype=int)
    powers = [np.linalg.matrix_power(W*(colour == i), l) for i in range(3)]
    den = np.linalg.matrix_power(W, l)
    good = total = cases = 0
    for outside in product(range(3), repeat=7):
        pairs = tuple(zip(outside, outside[1:]))
        colours = tuple(colour[p] for p in pairs)
        i = colours[0]
        if i != colours[1] or i != colours[-2] or i != colours[-1] or len(set(colours)) == 1:
            continue
        left, right = outside[-1], outside[0]
        mass = prod(W[p] for p in pairs)
        pair = left, right
        s = t = 0
        for inside in product(range(3), repeat=l-1):
            path = (left,)+inside+(right,)
            edges = tuple(zip(path, path[1:]))
            score = prod(W[p] for p in edges)
            t += score
            s += score * all(colour[p] == i for p in edges)
        assert t == den[pair] and s == powers[i][pair]
        if left == right == i:
            assert s == 10**l and t == 9**l+(12**l-9**l)//3
        else:
            assert s <= 1
        total += mass*t
        good += mass*s
        cases += 1
    assert cases and total > good > 0
    print("CT11 normalized failures", cases, "outside records, conditional mass",
          round((total-good)/total, 8))

    # The selected-coin test in StrongRec289 checks a path identity only.
    u = [1, 2, 3, 1]
    W = np.array([[u[v]*u[w] if v//2 == w//2 else 1+(v+w) % 2
                   for w in range(4)] for v in range(4)])
    vec = np.array([2, -1, 0, -1])
    assert vec @ W @ vec == -5
    print("Selected-coin test signed quadratic form", vec @ W @ vec)


if __name__ == "__main__":
    cyclic_ratios()
    arc_checks()
    cuts()
    gap_information()
    ct11()
    print(f"OK, largest floating equality residual {largest:.3g}")

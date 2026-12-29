"""Finite independent checks for U1–14. No Wilson chain or external input."""
from collections import deque
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, sqrt

import numpy as np

rng = np.random.default_rng(278414)
I3 = np.eye(3)


def polynomial():
    # x+y*phi with phi^2=phi+1. Integer arithmetic.
    def mul(p, q):
        a, b = p
        c, d = q
        return a*c+b*d, a*d+b*c+b*d
    def F(x):
        y = (1, 0)
        for a, b in [(0, 0), (-1, 0), (1, 0), (-2, 0), (2, 0), (0, 1)]:
            y = mul(y, (x[0]+a, x[1]+b))
        return y
    for x in [(2, 0), (1, 0), (0, 0), (-1, 0), (-2, 0), (0, -1)]:
        assert F(x) == (0, 0)
    a, b = F((-1, 1))
    assert a + min(3*b, 4*b)/2 > 0

    def moment(r):
        return comb(r, r//2) if r % 2 == 0 else -comb(r+1, (r+1)//2)//2
    assert (moment(6)-5*moment(4)+4*moment(2),
            moment(5)-5*moment(3)+4*moment(1)) == (-2, 1)
    assert 4*Q(9, 10)**128 < Q(1, 512)
    assert Q(512, 6)-16 >= 32
    print("U7 exact central angles 7, Haar (-2,1) in basis (1,phi), U10 constants OK")


def trees():
    # Keep the actual breadth-first tree and all changing subtree sizes.
    live = deque([1])
    size = {1: 1}
    leaf_cost, wrapped, tests = 1, 1, 0
    for n in range(1, 8193):
        assert len(live) == n and size[1] == n
        node = live.popleft()
        d = node.bit_length()-1
        assert (1 << d) <= n < (2 << d)
        assert leaf_cost <= 2*n*n and wrapped <= 4*n*n
        child = node
        depth = 0
        while child > 1:
            assert min(size[child], size[child ^ 1]) >= 1 << depth
            depth += 1
            child //= 2
            tests += 1
        assert depth == d
        size[node*2] = size[node*2+1] = 1
        live.extend((node*2, node*2+1))
        child = node
        while child > 0:
            old = size[child]
            size[child] += 1
            assert 2*size[child] >= 2*old+2
            child //= 2
        leaf_cost += 3*(1 << d)
        wrapped += 6*(1 << d)-1
        assert wrapped == 2*leaf_cost-(n+1)
    print("U8 trees 8192, split ancestor pairs", tests)


def unit(n=3):
    x = rng.normal(size=n)
    return x / np.linalg.norm(x)


def qm(q, p):
    a, b = q[1:], p[1:]
    return np.r_[q[0]*p[0]-a@b, q[0]*b+p[0]*a+np.cross(a, b)]


def inv(q):
    return q * np.array([1., -1., -1., -1.])


def comm(q, p):
    return qm(qm(q, p), qm(inv(q), inv(p)))


def near(a):
    return np.r_[sqrt(1-a@a), a]


def stable(a, b):
    return qm(np.r_[0., 2*np.cross(a, b)], qm(inv(near(a)), inv(near(b))))[1:]


def cross_checks():
    for j in range(1024):
        if j % 2 == 0:
            q, t = unit(4), unit(4)
        else:
            q, t = near(.2*unit()), near(.01*unit())
        c, w = comm(q, t), np.cross(q[1:], t[1:])
        s2 = w@w
        e = np.r_[1., 0., 0., 0.]
        r = max(np.linalg.norm(q-e), np.linalg.norm(t-e))
        assert abs(np.linalg.norm(c-e)**2-4*s2) < 1e-14
        assert abs(c[1:]@c[1:]-4*s2*(1-s2)) < 1e-14
        assert np.linalg.norm(c[1:]-2*w) <= 4*r*np.linalg.norm(q[1:])*np.linalg.norm(t[1:])+1e-14
    print("U5–6 quaternion tests 1024")


def covariance():
    # The 24 cube rotations have exactly isotropic second moment.
    group = []
    for indices in permutations(range(3)):
        for signs in product([-1, 1], repeat=3):
            g = I3[list(indices)] * np.array(signs)
            if np.linalg.det(g) > 0:
                group.append(g)
    group = np.array(group)
    assert len(group) == 24
    tests = 0
    for j in [1, 2, 3, 4]:
        r = (2/512)**(2**(j-1))/2
        p = 8*r**(2/3)
        for case in range(48):
            a = .66*r*unit()
            b = .89*r*unit() if case % 3 else a+1e-6*r*unit()
            dt = .38*r*unit()
            switch = bool(case % 2)

            def f(z):
                return (stable(b, z) if switch else stable(z, b))/r**2

            M = np.zeros((3, 3))
            for X in [.7*a+dt, .7*a-dt]:
                ZX = group @ X
                assert np.max(abs(ZX.T@ZX/24-I3*(X@X)/3)) < 2e-15*r**2
                # Retain only no rotations or both rotations, as in U10.
                M += .5*(1-p)**2 * np.outer(f(X), f(X))
                V = np.array([f(z) for z in ZX])
                M += .5*p**2*np.mean(np.sum(V*V, axis=1))*I3/3
            target = .49*(1-p)**3/(1+p)*np.outer(f(a), f(a))
            assert np.linalg.eigvalsh(M-target)[0] >= -3e-15
            tests += 1
    print("U9–10 split covariance cones", tests)


def generators(j):
    m = np.arange(-j, j+1)
    raise_op = np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)), -1)
    return [(raise_op+raise_op.T)/2, (raise_op-raise_op.T)/(2j), np.diag(m)]


def tensor(factors):
    t = np.ones((1, 1))
    for factor in factors:
        t = np.kron(t, factor)
    return t


def twirl():
    # A symmetric 6-axis law is enough for the exact second and fourth **bounds**.
    tests = 0
    for table in [[1.5], [1, 2], [.5, 1, .5], [.5, .5, .5, 1]]:
        angles = np.linspace(.002, .009, len(table))
        c = np.array([j*(j+1) for j in table])
        T = c@(angles**2)
        eyes = [np.eye(int(2*j+1)) for j in table]
        I = tensor(eyes)
        basis = []
        for i, j in enumerate(table):
            S = generators(j)
            assert np.linalg.norm(sum(A@A for A in S)-c[i]*eyes[i]) < 1e-14
            basis.append([2*angles[i]*sign*tensor([*eyes[:i], axis, *eyes[i+1:]])
                          for sign in (-1, 1) for axis in S])
        M2, M4 = np.zeros_like(I, complex), np.zeros_like(I, complex)
        for terms in product(*basis):
            H = sum(terms)
            H2 = H@H
            M2 += H2/6**len(table)
            M4 += (H2@H2)/6**len(table)
            tests += 1
        assert np.linalg.norm(M2/T-(4/3)*I) < 5e-12
        assert np.linalg.eigvalsh(M4)[-1] <= 48*T*T
        assert np.linalg.eigvalsh(M2-M4/12)[0] > T
    print("U11 finite spin moment evaluations", tests)


def su2(q):
    w, x, y, z = q
    return np.array([[w+1j*x, y+1j*z], [-y+1j*z, w-1j*x]])


def same_point():
    invariant = I3.flatten()/sqrt(3)
    for _ in range(64):
        g = unit(4)
        A = np.array([qm(qm(g, np.r_[0, e]), inv(g))[1:] for e in I3]).T
        assert np.linalg.norm(np.kron(A, A)@invariant-invariant) < 1e-14
    print("Coincident 1 x 1 invariant 64")


def bridges():
    # Two-dimensional reflecting 2 x 2 box. Both slots read shifted edges
    # of the same assigned field, with the same base-path moves.
    vertices = list(product(range(2), repeat=2))
    offsets = [(0, 0), (0, 1)]
    field = {(pt, axis): su2(unit(4)) for pt in product(range(3), repeat=2)
             for axis in [0, 1]}
    dim = 4
    eye = np.eye(dim, dtype=complex)
    rows = [[(i, .75, eye)] for i in range(4)]
    for i, pt in enumerate(vertices):
        for axis in (0, 1):
            if pt[axis]:
                continue
            q = list(pt)
            q[axis] += 1
            j = vertices.index(tuple(q))
            W = tensor([field[tuple(a+b for a, b in zip(pt, d)), axis] for d in offsets])
            rows[i].append((j, .125, W))
            rows[j].append((i, .125, W.conj().T))
    P = np.zeros((4, 4))
    K = np.zeros((4*dim, 4*dim), complex)
    ix = [slice(i*dim, i*dim+dim) for i in range(4)]
    for i, row in enumerate(rows):
        for j, p, U in row:
            P[i, j] += p
            K[ix[i], ix[j]] += p*U
    assert np.linalg.eigvalsh(K)[0] > -1e-14
    assert np.linalg.eigvalsh(K)[-1] < 1-1e-6
    m = 4
    V = rng.normal(size=4*dim)+1j*rng.normal(size=4*dim)
    Pm, Km = [np.linalg.matrix_power(A, m) for A in (P, K)]
    lhs, rhs, count = 0., 0., 0
    for x in range(4):
        paths = [(x, 1., eye)]
        for _ in range(m):
            paths = [(y, p*q, U@W) for i, p, U in paths for y, q, W in rows[i]]
        direct = np.zeros_like(eye)
        spectral = np.zeros_like(eye)
        v = V[ix[x]]
        for y in range(4):
            bucket = [(p, U) for z, p, U in paths if z == y]
            den = sum(p for p, _ in bucket)
            assert den == Pm[x, y]
            for p, U in bucket:
                rhs += 4*p*np.linalg.norm(v-U@V[ix[y]])**2
                for q, W in bucket:
                    weight = p*q/den
                    B = U@W.conj().T
                    direct += weight*B
                    lhs += weight*np.linalg.norm(v-B@v)**2
                    count += 1
            block = Km[ix[x], ix[y]]
            spectral += block@block.conj().T/den
        assert np.linalg.norm(direct-spectral) < 2e-13
        assert np.linalg.eigvalsh(direct)[0] > -1e-13
    energy = 8*np.vdot(V, V-K@V).real
    assert lhs <= rhs+1e-12 <= m*energy+1e-11
    assert abs(rhs-8*np.vdot(V, V-Km@V).real) < 1e-10
    # Longer length for the scalar mixing and operator upper bounds in U13.
    m = 64
    Pm, Km = [np.linalg.matrix_power(A, m) for A in (P, K)]
    assert Pm.min() > .125 and Pm.max() < .5
    normpower = np.linalg.eigvalsh(K)[-1]**m
    for x in range(4):
        spectral = sum(Km[ix[x], ix[y]]@Km[ix[x], ix[y]].conj().T/Pm[x, y]
                       for y in range(4))
        upper = 8*normpower*Km[ix[x], ix[x]]
        assert np.linalg.eigvalsh(upper-spectral)[0] >= -1e-13
        assert np.linalg.eigvalsh(upper)[-1] <= 4*normpower+1e-13
    print("U13–14 ordered bridge pairs", count, "lhs/rhs", round(lhs/rhs, 7))


if __name__ == "__main__":
    polynomial()
    trees()
    cross_checks()
    covariance()
    twirl()
    same_point()
    bridges()

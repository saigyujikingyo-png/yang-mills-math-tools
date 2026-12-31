"""Independent finite checks for SB2--20. No Wilson simulation or output files."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import log
import mpmath as mp
import numpy as np

rng = np.random.default_rng(286409)
planes = tuple(combinations(range(4), 2))


def moments():
    mp.mp.dps = 85
    k = 160
    a = [6 - 2*mp.cos(2*mp.pi*j/k) for j in range(k)]
    w = [1/(k*mp.sqrt(x*(x+4))) for x in a]
    r = [2/(x+2+mp.sqrt(x*(x+4))) for x in a]
    for x, y, z in zip(a, w, r):
        assert abs((x+2)*z-1-z*z) < mp.mpf("1e-80")
        assert abs(k*y*(x+2-2*z)-1) < mp.mpf("1e-80")
    K = [sum(z*y**j for z, y in zip(w, r)) for j in range(97)]
    tail = []
    for d in range(7):
        h = mp.matrix([[K[i+j] for j in range(d+1)] for i in range(d+1)])
        c = mp.lu_solve(h, mp.matrix([1]+[0]*d))
        f = [sum(c[j]*K[i+j] for j in range(d+1)) for i in range(90)]
        assert abs(f[0]-1) < mp.mpf('1e-65')
        assert all(abs(v) < mp.mpf('1e-65') for v in f[1:d+1])
        remainder = K[0]*max(r)**90*sum(map(abs, c))/mp.sqrt(1-max(r)**2)
        assert remainder < mp.mpf('1e-46')
        tail.append(float(mp.norm(f[1:]) + remainder))
    assert all(t > u > 0 for t, u in zip(tail, tail[1:]))
    print("SB3 discrete positive measure, 160 atoms before merging, future norms:", tail)


def deriv(a, axis):
    return np.roll(a, -1, axis=axis) - a


def adj(a, axis):
    return np.roll(a, 1, axis=axis) - a


def curl(q):
    return np.stack([deriv(q[j], i)-deriv(q[i], j) for i, j in planes])


def codiv(h):
    result = np.zeros((4,)+h.shape[1:])
    for z, (i, j) in zip(h, planes):
        result[j] += adj(z, i)
        result[i] -= adj(z, j)
    return result


def hodge():
    count = 0
    for shape in ((9, 8, 5, 7), (10, 9, 6, 4), (11, 10, 7, 5)):
        symbol = sum(2-2*np.cos(2*np.pi*u/n)
                     for u, n in zip(np.indices(shape, sparse=True), shape))
        symbol[(0,)*4] = 1.
        for trial in range(4):
            h = np.zeros((6,)+shape)
            h[-1, :3, 0] = rng.normal(size=(3,)+shape[2:])
            j = codiv(h)
            a = np.stack([np.fft.ifftn(np.fft.fftn(z)/symbol).real for z in j])
            assert not np.any(a[:2])
            f = curl(a)
            assert np.max(np.abs(codiv(f)-j)) < 1e-12
            assert abs(np.sum((h-f)*f)) < 1e-11
            b = rng.normal(size=a.shape)
            b[:, :3, 0] = 0.
            db = curl(b)
            q = curl(a+b)
            assert abs(np.sum(q*q-f*f-db*db)) < 2e-10
            count += 1
    print("SB2/4/5 periodic projection and exact excess-energy identities:", count)


def angular():
    # Reduced scale ratios keep the full two-dimensional arrays small.
    M = 2
    sizes = [12, 36, 108, 324]
    energies = []
    radii = []
    for R in sizes:
        t, x = np.ogrid[-2*R-3:2*R+4, -2*R-3:2*R+4]
        w = .5+np.maximum(0, abs(x)-M-2)
        f = np.clip(.5+(t-.5)/(2*w), 0, 1)
        rad = np.maximum(abs(t), abs(x))
        cut = np.clip(2-rad/R, 0, 1)
        u = cut*deriv(f, 0)
        v = cut*deriv(f, 1)
        assert np.array_equal(u[:, 2*R+3], (t[:, 0] == 0))
        interior = rad <= M
        assert np.all(u[interior] == np.broadcast_to(t == 0, u.shape)[interior])
        assert not np.any(v[interior])
        omega = deriv(v, 0)-deriv(u, 1)
        grad = deriv(cut, 0)**2+deriv(cut, 1)**2
        nz = (abs(omega) > 1e-12) | (grad > 0)
        assert rad[nz].min() >= R-1 and rad[nz].max() <= 2*R+1
        radii.append((rad[nz].min(), rad[nz].max()))
        energy = np.sum(omega**2)*np.sum(cut**2)+np.sum(grad)*np.sum(u*u+v*v)
        energies.append(energy)
    assert all(x[1] < y[0] for x, y in zip(radii, radii[1:]))
    h = np.array([1/(M+1+log(R)) for R in sizes])
    energy = np.cumsum(h**2*energies)/np.cumsum(h)**2
    assert np.all(np.diff(energy) < 0)
    print("SB7 disjoint annuli, squared costs of partial mixtures:", energy)


def multiply(a, b):
    c = a[..., :1]*b[..., :1] - np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)
    v = (a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:]
         + np.cross(a[..., 1:], b[..., 1:]))
    return np.concatenate((c, v), axis=-1)


def axis_exp(a, direction):
    result = np.zeros(a.shape+(4,))
    result[..., 0] = np.cos(a)
    result[..., direction] = np.sin(a)
    return result


def face_losses(q):
    losses = []
    for i, j in planes:
        p = multiply(q[i], np.roll(q[j], -1, axis=i))
        r = multiply(q[j], np.roll(q[i], -1, axis=j))
        losses.append(.5*np.sum((p-r)**2, axis=-1))
    return np.stack(losses)


def wilson():
    count = 0
    cases = 0
    for n in (10, 11, 12):
        t, x, y, z = np.indices((n,)*4)-n//2
        rad = np.maximum.reduce([abs(t), abs(x), abs(y), abs(z)])
        w = .5+np.maximum(0, abs(x)-2)
        f = np.clip(.5+(t-.5)/(2*w), 0, 1)
        cut = np.clip((n//2-1-rad)/(n//2-3), 0, 1)
        raw = np.zeros((4,)+(n,)*4)
        raw[0], raw[1] = cut*deriv(f, 0), cut*deriv(f, 1)
        for r in (.07, .54, np.pi/2):
            a = rng.uniform(-.2, .2, raw.shape)
            a[:2] = 0
            a[:, (rad > 1) | ((t >= 1) & (x == 0))] = 0
            b = raw*r
            q = axis_exp(a, 1)
            transformed = axis_exp(b, 2)
            h = axis_exp(-r*(t >= 1), 2)
            inverse = h*np.array([1, -1, -1, -1])
            for mu in (2, 3):
                transformed[mu] = multiply(multiply(h, q[mu]), inverse)
                assert np.allclose(transformed[mu][x == 0], q[mu][x == 0], atol=1e-14)
            wall = (x == 0) & (t != 0)
            assert np.allclose(transformed[0][wall], q[0][wall], atol=1e-14)
            full = face_losses(transformed)-face_losses(q)
            assert np.max(abs(full-2*np.sin(.5*curl(b))**2)) < 1e-13
            count += full.size
            for mu in (2, 3):
                near = (a[mu] != 0) & (t == 0) & (x == 0)
                e = q[mu][near]
                moved = multiply(multiply(axis_exp(np.full(len(e), -r), 2), e),
                                 axis_exp(np.full(len(e), r), 2))
                assert abs(2*np.sum((moved-e)**2)-
                           8*np.sin(r)**2*np.sum(np.sin(a[mu][near])**2)) < 1e-12
            cases += 1
    print("SB8 exact Wilson face comparisons:", count, "fields:", cases)


def selecting():
    perms = tuple(permutations(range(3)))
    # status 0 absent, 1 visible only, 2 full. Joint law can depend on all statuses.
    z = a = c2 = hit = trials = 0
    for config in product(range(3), repeat=6):
        groups = config[:3], config[3:]
        ta = groups[0].count(2)*groups[1].count(2)
        tc = (3-groups[0].count(0))*(3-groups[1].count(0))
        success = 0
        for orders in product(perms, repeat=2):
            success += all(next((g[i] for i in p if g[i]), 0) == 2
                           for p, g in zip(orders, groups))
            trials += 1
        rate = Fraction(success, len(perms)**2)
        assert rate == (Fraction(ta, tc) if tc else 0)
        mass = 1+(sum((j+1)*v for j, v in enumerate(config))**2 % 23)
        z += mass
        a += mass*ta
        c2 += mass*tc*tc
        hit += mass*rate
    assert a*a <= hit*c2
    for _ in range(150):
        p, q = np.exp(rng.normal(size=(2, 9, 13)))
        rows = rng.permutation(9)
        cols = rng.permutation(13)
        q = q[rows][:, cols]
        tolerance = .5
        event = np.log(q/p) >= -tolerance
        full = np.sum(np.sqrt(p*q), axis=1)
        visible = np.sqrt(p.sum(1)*q.sum(1))
        assert np.all(visible >= full)
        assert np.all(full >= np.exp(-tolerance/2)*np.sum(p*event, axis=1))
    print("SB13 shuffled outcomes:", trials, "SB14 pairs of finite rows:", 150*9)


def window_checks():
    for j in range(36):
        beta = mp.mpf('1.49')**j
        def norm(b):
            return 2*mp.exp(-b)*mp.besseli(1,b)/b
        assert norm(beta/2)/norm(6*beta) < 12**mp.mpf('1.5')
    print("SB17 normalization ratios:", 36)
    cross = []
    for nt in (5, 6, 7, 12, 19, 32, 40):
        theta = 2*np.pi*np.arange(nt)/nt
        z = 2-2*np.cos(theta)
        x, y, w = np.ix_(z,z,z)
        m = x+y+w
        denom = np.where(m > 0, m, 1.)
        disc = np.sqrt(denom*(denom+4))
        r = 2/(2+denom+disc)
        green = (r+r**(nt-1))/(disc*(1-r**nt))
        four = sum(-np.cos(p)*np.mean(x*(x+t)/np.where(m+t>0,m+t,1.))
                   for p,t in zip(theta,z)) * (3/nt)
        three = 3*np.mean(x*(y+w)*green)
        assert abs(four-three) < 5.e-14 and three > 0.
        cross.append(three)
    print("SB18 finite circular Fourier check:", len(cross), "largest-grid value:", cross[-1])


if __name__ == "__main__":
    moments()
    hodge()
    angular()
    wilson()
    selecting()
    window_checks()

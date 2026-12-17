"""Offline finite checks for XF1–84 and the anchor audit. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('This check requires the local Mathlib cache')
    source = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2',
                           '-DwarningAsError=true', str(source)],
                          text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    expected = sorted(re.findall(r'^theorem (\w+)', source.read_text(), flags=re.M))
    found = re.findall(r"'Fold173\.(\w+)' depends on axioms: \[([^]]*)\]", proc.stdout)
    assert len(expected) == len(set(expected)) == 69
    assert sorted(n for n, _ in found) == expected
    assert all(set(items.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, items in found)
    print('XF1–84 and anchors  local Lean audit passed for', len(found), 'finite lemmas')


def close(a, b, atol=3e-11):
    np.testing.assert_allclose(a, b, atol=atol, rtol=1e-11)


def mul(a, b):
    w = a[..., :1]*b[..., :1] - (a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True)
    v = a[..., :1]*b[..., 1:]+a[..., 1:]*b[..., :1]+np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((w, v), axis=-1)


def conj(a):
    return a*np.array([1, -1, -1, -1])


def expq(z):
    t = np.sqrt((z*z).sum(-1, keepdims=True))
    return np.concatenate((np.cos(t), np.sinc(t/np.pi)*z), axis=-1)


def logq(a):
    v = a[..., 1:]
    t = np.sqrt((v*v).sum(-1, keepdims=True))
    return v*np.arcsin(t)/t


def step(x, axis):
    return tuple(v+(k == axis) for k, v in enumerate(x))


class Box:
    """Enumerate cells in the original positive directions before restricting."""
    def __init__(self, sides):
        self.sides = sides
        self.dim = k = len(sides)
        self.x = list(product(*(range(n+1) for n in sides)))
        distance = lambda x: min(min(c, n-c) for c, n in zip(x, sides))
        self.i = [x for x in self.x if distance(x)]
        self.e = [(x, a) for x in self.x for a in range(k) if x[a] < sides[a]]
        self.depth = np.array([min(distance(x), distance(step(x, a))) for x, a in self.e])
        self.er = np.array([j for j, (x, a) in enumerate(self.e)
                            if x in self.i or step(x, a) in self.i])
        self.wall = np.setdiff1d(np.arange(len(self.e)), self.er)
        self.g = np.zeros((len(self.e), len(self.i)))
        ix = {x: j for j, x in enumerate(self.i)}
        self.ends = []
        for j, (x, a) in enumerate(self.e):
            y = step(x, a)
            if x in ix:
                self.g[j, ix[x]] = -1.
            if y in ix:
                self.g[j, ix[y]] = +1.
            self.ends.append([ix.get(x, len(self.i)), ix.get(y, len(self.i))])
        self.ends = np.asarray(self.ends)
        ei = {edge: j for j, edge in enumerate(self.e)}
        self.p, self.paths = [], []
        for x in self.x:
            for a, b in combinations(range(k), 2):
                if x[a] >= sides[a] or x[b] >= sides[b]:
                    continue
                edges = [ei[x, a], ei[step(x, a), b], ei[step(x, b), a], ei[x, b]]
                if any(j in self.er for j in edges):
                    self.p.append((x, a, b))
                    self.paths.append(edges)
        self.paths = np.array(self.paths)
        self.allcurl = np.zeros((len(self.p), len(self.e)))
        self.allcurl[np.arange(len(self.p))[:, None], self.paths] = [1, 1, -1, -1]
        self.d = self.allcurl[:, self.er]
        self.grad = self.g[self.er]
        self.lap = self.grad.T @ self.grad
        self.hodge = self.d.T @ self.d + self.grad @ self.grad.T
        self.k = np.linalg.solve(self.hodge, self.d.T)
        self.p2 = self.d @ self.k
        self.q = np.eye(len(self.p))-self.p2
        self.pt_depth = self.depth[self.paths].min(1)

    def curvature(self, z):
        a = expq(z)
        p, q, r, s = [a[..., self.paths[:, k], :, :] for k in range(4)]
        hol = mul(mul(p, q), mul(conj(r), conj(s)))
        f = np.sqrt(2/(1+hol[..., :1])) * hol[..., 1:]
        return hol, f

    def nonlinear(self, z):
        return self.curvature(z)[1] - spatial(self.allcurl, z)


def spatial(op, z):
    return np.einsum('ij,...jac->...iac', op, z, optimize=True)


def rotate(op, z):
    return np.einsum('iab,...ibc->...iac', op, z, optimize=True)


def mixed(angles):
    # Orthogonal basis of means and differences, first lift then second.
    m = np.array([[1, 1, 0, 0], [0, 0, 1, 1],
                  [1, -1, 0, 0], [0, 0, 1, -1]])/np.sqrt(2.)
    r = np.broadcast_to(np.eye(4), (len(angles), 4, 4)).copy()
    c, s = np.cos(angles), np.sin(angles)
    r[:, 2, 2] = c
    r[:, 2, 3] = -s
    r[:, 3, 2] = s
    r[:, 3, 3] = c
    return m.T @ r @ m


def gauge_chart(rng):
    count = 0
    for k in (3, 4):
        for m in (2, 3, 4):
            n = (m,)*(k-1)+(m+1,) if (k, m) != (4, 4) else (2, 3, 4, 5)
            box = Box(n)
            g, d, h = box.grad, box.d, box.hodge
            assert np.linalg.eigvalsh(h)[0] > 0
            close(d @ g, 0.)
            close(box.grad.T @ box.k, 0.)
            close(box.p2 @ box.p2, box.p2)
            close(box.p2, box.p2.T)
            close(box.q @ d, 0.)
            assert np.linalg.norm(box.q @ box.allcurl[:, box.wall]) > 0.5
            eig = np.linalg.eigvalsh(box.lap)
            expected = [sum(4*math.sin(math.pi*i/(2*s))**2 for i, s in zip(t, n))
                        for t in product(*(range(1, s) for s in n))]
            close(eig, sorted(expected))
            gi = np.linalg.inv(box.lap)
            var = np.sum((g @ gi)**2, axis=1)
            close(var.sum(), np.trace(gi))
            assert max(np.diag(gi)) < 1 and max(var) < 1
            weights = m/(1+box.depth[box.er]) if k == 4 else np.full(len(box.er), m)
            pw = (g @ gi @ g.T) * (weights[:, None]/weights[None, :])**.25
            close(pw @ pw, pw)
            # Differentiate the true SU(2) left gauge action at nonzero divergence.
            z0 = rng.normal(size=(len(box.e), 3))*.017
            directions = np.eye(3*len(box.i)).reshape(-1, len(box.i), 3)
            directions = np.pad(directions, ((0, 0), (0, 1), (0, 0)))
            step_h = 1.e-20
            factors = expq(1j*step_h*directions)
            a, b = [factors[:, jj] for jj in box.ends.T]
            signs = []
            for scale in (1., .5):
                z = scale*z0
                u = mul(mul(a, expq(z)), conj(b))
                deriv = logq(u).imag / step_h
                minus = -np.einsum('ie,jec->jic', box.g.T, deriv, optimize=True).reshape(len(deriv), -1).T
                ref = np.kron(box.lap, np.eye(3))
                assert np.linalg.norm(minus-minus.T) > .001
                assert np.linalg.slogdet(minus)[0] == 1
                signs.append(np.linalg.slogdet(minus)[1]-np.linalg.slogdet(ref)[1])
                x, y = (directions[:, jj] for jj in box.ends.T)
                pred = x-y-np.cross(z, x+y)
                linear = -np.einsum('ie,jec->jic', box.g.T, pred, optimize=True).reshape(len(deriv), -1).T
                close(np.trace(np.linalg.solve(ref, linear-ref)), 0., 4e-10)
            assert 3.8 < signs[0]/signs[1] < 4.2
            count += 1
    print('XF7–14,31   real gauge differentials, covariance and Hodge projectors in',
          count, 'boxes')


def extension(rng):
    total = 0
    for k in (3, 4):
        for m in range(3, 10):
            coords = np.indices((m+1,)*k).reshape(k, -1).T
            unit = 2*coords/m-1
            rho = np.max(abs(unit), axis=1)
            outside = rho == 1
            # Angular values may have arbitrarily large oscillation.
            values = rng.normal(size=(len(coords), 4))
            values /= np.linalg.norm(values, axis=1, keepdims=True)
            nearest = np.rint((1+unit/np.maximum(rho[:, None], .5))*m/2).astype(int)
            idx = np.ravel_multi_index(nearest.T, (m+1,)*k)
            b = values[0]+np.maximum(0, 2*rho-1)[:, None]*(values[idx]-values[0])
            p = rng.normal(size=4)
            p /= 5*np.linalg.norm(p)
            rays = b-p
            rays /= np.linalg.norm(rays, axis=1, keepdims=True)
            t = rays @ p
            out = p+rays*(np.sqrt(1-p@p+t*t)-t)[:, None]
            close(out[outside], values[outside])
            close(np.sum(out**2, axis=1), 1.)
            total += len(coords)
    print('XF3–6   projected', total, 'points with exact boundary values')


def solve_map(box, z, r, s, *, backwards=False, nsteps=16):
    # All wall values are prescribed by the common edge rotation.
    ir = box.er
    if backwards:
        rinv = r.transpose(0, 2, 1)
        base = z + 0.
        gam = box.nonlinear(z)
        out = rotate(rinv, z)
        for _ in range(nsteps):
            h = gam - rotate(s, box.nonlinear(out))
            u = base.copy()
            u[..., ir, :, :] += spatial(box.k, h)
            out = rotate(rinv, u)
    else:
        base = rotate(r, z)
        gam = rotate(s, box.nonlinear(z))
        out = base.copy()
        for _ in range(nsteps):
            h = box.nonlinear(out)-gam
            out[..., ir, :, :] = base[..., ir, :, :] - spatial(box.k, h)
    return out


def sq(z):
    return float(np.sum(z*z))


def pairing(a, b):
    return float(np.sum(a*b))


def hodge(rng):
    box = Box((2, 2, 2, 3))
    d, ir, q = box.allcurl, box.er, box.q
    z0 = rng.normal(size=(len(box.e), 4, 3))*.014
    side = len(box.e)
    ep = np.array([x[-1] for x, _ in box.e])
    pp = np.array([x[-1] for x, _, _ in box.p])
    phi = np.array([0., .75, math.pi, math.pi])
    r, s = mixed(phi[ep]), mixed(phi[pp])
    rinv = r.transpose(0, 2, 1)
    ratios, spread = [], []
    for scale in (1., .5, .25):
        z = z0*scale
        hol, f = box.curvature(z)
        close(sq(f)/2, np.sum(1-hol[..., 0]))
        rz = rotate(r, z)
        y = solve_map(box, z, r, s)
        back = solve_map(box, y, r, s, backwards=True)
        close(back, z)
        close(y[box.wall], rz[box.wall])
        close(spatial(box.grad.T, (y-rz)[ir]), 0.)
        hy, fy = box.curvature(y)
        close(sq(fy)/2, np.sum(1-hy[..., 0]))
        h = box.nonlinear(y)-rotate(s, box.nonlinear(z))
        close((rz-y)[ir], spatial(box.k, h))
        e = spatial(d, rz)-rotate(s, spatial(d, z))
        b = spatial(q, spatial(d, rz))
        wallb = spatial(q, spatial(d[:, box.wall], rz[box.wall]))
        close(wallb, b)
        sg = rotate(s, box.nonlinear(z))
        qh = spatial(q, h)
        lhs = np.sum(hol[..., 0]-hy[..., 0]) - (sq(spatial(d, rz))-sq(spatial(d, z)))/2
        no_boundary = pairing(e, sg)+pairing(spatial(q, sg), h)+sq(qh)/2
        close(lhs, no_boundary+pairing(b, h))
        assert abs(lhs-no_boundary) > 1.e-10
        ratios.append(abs(lhs-no_boundary))
        raw = box.nonlinear(rz)-sg
        inactive = np.max(abs(raw), axis=(1, 2)) < 1.e-13
        assert np.any(inactive)
        spread.append(np.max(abs(h[inactive])))
        assert spread[-1] > 1.e-11
    assert all(6 < x/y < 10 for x, y in zip(ratios, ratios[1:]))
    # Uniform interchange and identity must be exact at the path endpoints.
    for a in (0., math.pi, -math.pi):
        rr, ss = mixed(np.full(side, a)), mixed(np.full(len(box.p), a))
        out = solve_map(box, z0, rr, ss)
        close(out, z0[:, [1, 0, 3, 2]] if a else z0)
    # Independent complex-step check of the interior Jacobian and determinant.
    z = z0
    y = solve_map(box, z, r, s)
    h = 1.e-24
    m = len(ir)*12
    k = np.kron(box.k, np.eye(12))
    eye = np.eye(m)
    dirs = np.zeros((m, len(box.e), 4, 3))
    dirs[:, ir] = eye.reshape(m, len(ir), 4, 3)
    yprime = solve_map(box, z+1j*h*dirs, r, s).imag/h
    exact = yprime[:, ir].reshape(m, m).T
    dg = lambda data: box.nonlinear(data+1j*h*dirs).imag/h
    num = rotate(r, dirs)[:, ir] + spatial(box.k, rotate(s, dg(z)))
    den = eye+k @ dg(y).reshape(m, -1).T
    implied = np.linalg.solve(den, num.reshape(m, m).T)
    close(implied, exact)
    sign, ld = np.linalg.slogdet(exact)
    assert sign == 1 and abs(ld) > 1.e-8
    numrel = eye+k @ rotate(s, box.nonlinear(z+1j*h*rotate(rinv, dirs)).imag/h).reshape(m, -1).T
    close(ld, np.linalg.slogdet(numrel)[1]-np.linalg.slogdet(den)[1])
    # Reversibility of the true field action, before the energy compensation.
    yr = solve_map(box, y+1j*h*dirs, r, s, backwards=True)
    inv = yr.imag[:, ir].reshape(m, m).T/h
    close(exact @ inv, eye)
    print('XF29–35   ordered Wilson faces and', m, 'coordinates, log-Jacobian',
          f'{ld:.8g}, boundary pairing {ratios[0]:.8g}, inactive residual {spread[0]:.8g}')


def positive_bound(rng):
    # Compute the majorant directly with absolute discrete operators on a box.
    b = Box((2, 3, 3, 3))
    ir = b.er
    area = len(b.p)
    z = rng.normal(size=(len(b.e), 4, 3))*3.e-6
    a = abs(b.d) @ abs(b.k)
    p = abs(b.q)
    u = abs(b.allcurl) @ np.linalg.norm(z.reshape(len(z), -1), axis=1)
    f = abs(b.q @ b.allcurl[:, b.wall]) @ np.linalg.norm(z[b.wall].reshape(len(b.wall), -1), axis=1)
    hstar = np.zeros(area)
    for _ in range(22):
        hstar = 8*(u+a @ hstar)**2
    v = u+a @ hstar
    n = 8*v[:, None]*a
    assert np.linalg.norm(n, 2) < 0.5
    majorant = np.linalg.solve(np.eye(area)-n.T, n.T @ f+8*p @ (u*u))
    assert np.min(majorant) >= 0
    for _ in range(13):
        mask = rng.random(len(b.e)) < .01
        mask[ir[0]] = True
        active = (abs(b.allcurl) @ mask) > 0
        r = mixed(rng.uniform(-math.pi, math.pi, len(b.e))*mask)
        s = mixed(np.zeros(area))
        y = solve_map(b, z, r, s)
        h = b.nonlinear(y)-b.nonlinear(z)
        hn = np.linalg.norm(h.reshape(area, -1), axis=1)
        assert np.all(hn <= hstar)
        assert np.all(hn <= 8*u*u*active+n @ hn+3.e-19)
        lft = (f + 8*p @ (u*u)) @ hn
        rgt = 8*((f+majorant)*u*u) @ active
        assert 0 < lft <= rgt
        assert np.any(np.logical_and(~active, hn > 1e-20))
    print('XF36–48   13 active subsets checked with the full nonlocal majorant')


def scales():
    half, quarter = F(1, 2), F(1, 4)
    total4 = total3 = 0
    large_child = False
    for j in range(2, 162):
        step_size = F(1, 2*(j+1))
        face_batches = 0
        for i in range(j):
            y = (i+1)*step_size
            r = half-y
            a = 4*(r+step_size)-2
            if i == 0:
                assert a == 0 and a-2*r == -1+2*step_size
                assert -3*r <= -1
            else:
                assert a-2*r <= -1
                assert -2+4*step_size+r <= -1
            assert a/4-half-r == -1+step_size
            assert a+F(4, 3)*(1-2*r) <= 4*step_size
            assert F(2, 3)-F(4, 3)*r+a/3 == F(4, 3)*step_size
            assert r >= step_size
            total4 += 1
            x = y
            while True:
                face_batches += 1
                s = half-x
                assert s >= step_size
                fail = s-r-2
                if x >= quarter:
                    assert fail+3*s <= -1
                    assert -4*x+F(4,3)*(half+y) <= 0
                    break
                child = half-2*x
                assert fail+3*s-child == -1+y-2*x <= -1
                assert -4*x+F(4,3)*(y+2*x) <= 0
                assert fail+3*(s-child)+child == -F(3, 2)+y <= -1
                if fail+3*(s-child) > -F(3, 2):
                    large_child = True
                x *= 2
                total3 += 1
        assert r == step_size and 4*r-2+F(4,3) <= 0
        assert j <= face_batches <= 2*j+1
    assert large_child
    # No bound on an L^(4/3) moment for beta^2 |z|^4 follows just from L^1.
    for n in range(2, 41):
        size, charge = n**6, n**6
        assert charge/size == 1 and F(n**8, size) == n**2
    calls = 0
    for ell in (2**16, 2**20, 3*2**22):
        for root in (5, 17, 43, 89):
            beta = root**2
            for r in (ell, ell//3, ell//root+1, ell//root, ell//beta+1):
                d = max(1, root*r//ell)
                gradient = F(ell**2*r, d)
                broad = F(root*ell**2*r, beta)
                narrow = F(ell**4*d, beta*r) if r*root >= ell else F(ell**2*r, 1)
                target = F(ell**3, root)
                assert gradient <= 2*target and max(broad, narrow) <= target
                calls += 1
    print('XF16–28,52  ', total4, 'volume levels,', total3,
          'face refinements,', calls, 'cut prices')


def mesh():
    # Uniform shift for finite parent boxes. Test the two different hit rates.
    total = 0
    for r in range(13, 84):
        length = 19*r+7
        n = (4*length+3*r)//(6*r)
        marks = [(k*length+n//2)//n for k in range(1, n)]
        counts = np.zeros(length+1, int)
        cost = np.zeros(length+1)
        shifts = list(range(-(r//8), r//8+1))
        for off in shifts:
            cuts = np.array(marks)+off
            lens = np.diff(np.r_[0, cuts, length])
            assert np.min(lens) >= r and np.max(lens) <= 2*r
            counts[cuts] += 1
            t = np.arange(length+1)
            cost += 1/(1+np.min(abs(t[:, None]-cuts), axis=1))
            total += 1
        hit = F(int(counts.max()), len(shifts))
        assert hit <= F(8, r) and hit**2 <= F(64, r*r)
        assert (cost*r/len(shifts)).max() <= 16*(1+math.log(r))
    print('XF18–23   tested', total, 'shifted meshes, old-wall and double-hit prices')


def anchors():
    # Test integer subdivisions with both upper and lower length constraints.
    pieces = 0
    for n in range(1, 321):
        for t in range(1, n+1):
            number = (n+t-1)//t
            assert (t+1)//2 <= n//number <= (n+number-1)//number <= t
            pieces += 1
    rng = np.random.default_rng(173131)
    shifts = old_hits = fresh_hits = 0
    # Positive test data on genuine 4D edges. A transverse cut doubles an
    # edge's multiplicity, even if it was previously on the outer boundary.
    for b, s in [(8, 9), (9, 13), (11, 18), (15, 21)]:
        r = b*(s-1)+1
        lengths = np.array([r, r+3, 2*r-5, r+7])
        assert b*b < r and (r+b-1)//b == s
        offsets = list(range(-(s//8), s//8+1))
        alpha = np.array(list(product(offsets, repeat=4)))
        shifts += len(alpha)
        cuts = []
        for i, m in enumerate(lengths):
            count = (4*m+3*s)//(6*s)
            base = (np.arange(1, count)*m+count//2)//count
            outer = np.c_[np.zeros(len(alpha), int), base+alpha[:, i, None],
                          np.full(len(alpha), m, int)]
            dx = np.diff(outer)
            assert dx.min() >= s and dx.max() <= 2*s
            cuts.append(outer[:, 1:-1])
        h0 = hw = F(0)
        w = np.zeros(len(alpha), dtype=int)
        # For a child edge rho is at most s+1. Scale by the LCM so that
        # both the multiplicity and the two price tables are exact.
        lcm = math.lcm(*range(1, s+2))
        numer = np.zeros(len(alpha), dtype=np.int64)
        assert len(alpha)*128*8*s*lcm*1000 < 2**63
        for j in range(128):
            axis = j % 4
            x = rng.integers(np.ones(4, int), lengths-1)
            if j % 5 != 0:
                k = (axis+1) % 4
                x[k] = cuts[k][j % len(alpha), 0]
            if j % 3 == 0:
                x[(axis+2) % 4] = 0
            if j % 7 == 0:
                k = (axis+3) % 4
                x[k] = cuts[k][j % len(alpha), -1]
            y = x.copy()
            y[axis] += 1
            old = any(x[k] in (0, lengths[k]) for k in range(4) if k != axis)
            rho0 = 1+int(min(x.min(), (lengths-y).min()))
            multiplicity = np.ones(len(alpha), int)
            rho = np.full(len(alpha), rho0, int)
            for k in range(4):
                dist = np.minimum(abs(cuts[k]-x[k]), abs(cuts[k]-y[k])).min(axis=1)
                if k != axis:
                    multiplicity[dist == 0] *= 2
                rho = np.minimum(rho, 1+dist)
            assert np.all(lcm % rho == 0)
            d = (multiplicity > 1) & (not old)
            old_hits += int(((multiplicity > 1) & old).sum())
            fresh_hits += int(d.sum())
            extra = multiplicity-1+d
            charged = multiplicity*s*(lcm//rho)
            assert int(extra.sum())*s <= 192*len(alpha)
            mean_g = F(int(charged.sum()), lcm*len(alpha))
            assert mean_g <= F(8*s, rho0)+1024*sum(F(1, a) for a in range(1, 2*s+2))
            price = 1+(j*151) % 997
            h0 += price
            hw += F(r*price, rho0)
            w += extra*price
            numer += charged*price
        trial = [(s*int(wj))/h0+F(int(gj), lcm*b**7)/(h0+hw/(b**8))
                 for wj, gj in zip(w, numer)]
        avg = sum(trial)/len(trial)
        assert avg < 256
        assert sum(x <= 2*avg for x in trial)*2 >= len(trial)
        assert max(trial) > min(trial) > 0
    assert old_hits and fresh_hits
    # A full new-wall anchor mesh has no random free wall site. Relative
    # quaternions are exactly one in the interior, with no projection needed.
    for beta in (11, 53):
        sides = np.array([7, 8, 9, 10])
        x = np.indices(sides+1).reshape(4, -1).T
        depth = np.minimum(x, sides-x).min(axis=-1)
        z = rng.normal(size=(len(x), 3))
        z *= beta**-4/np.linalg.norm(z, axis=1, keepdims=True)
        z[(depth > 0) | (x[:, 0] == 0)] = 0
        a = expq(z)
        cost = 0
        for k in range(4):
            idx = np.where(x[:, k] < sides[k])[0]
            nxt = idx+int((sides[k+1:]+1).prod())
            assert np.all(x[nxt]-x[idx] == np.eye(4, dtype=int)[k])
            length = np.linalg.norm(a[nxt]-a[idx], axis=1)
            assert length.max() <= 2*beta**-4
            rho = 1+np.minimum(depth[idx], depth[nxt])
            cost += beta**2*((1+sides[0]/rho)*length**4).sum()
        assert 0 < cost <= 2000*sides[0]**4*beta**-14
    assert 48+8+2+1+4 == 63 and 8+F(1, 4)+3*F(63, 4) == F(111, 2) < 56
    assert math.ceil(F(3, 4)*160001+61) == 120062
    print('Anchor    ', pieces, 'mesh intervals,', shifts, '4D displacements,',
          old_hits, 'old-wall hits,', fresh_hits, 'fresh-wall hits and 2 thin cases')


def gates():
    # A finite 2D section: generate the prefix through each leaf in order.
    # All weights are evaluated on the whole test grid, including leaf corners.
    x, y = np.indices((58, 54))
    coords = [x, y]
    shapes = []
    def divide(intervals, weight):
        sizes = [b-a for a, b in intervals]
        axis = int(np.argmax(sizes))
        a, b = intervals[axis]
        if b-a <= 11:
            projected = [np.clip(c, lo, hi-1) for c, (lo, hi) in zip(coords, intervals)]
            for point in product(*(range(lo, hi) for lo, hi in intervals)):
                selected = (projected[0] == point[0]) & (projected[1] == point[1])
                changes = np.where(selected & (weight > 0))
                v = weight[changes]
                shapes.append((point, changes, v))
            return
        cut = (a+b)//2
        width = max(1, (b-a)//10)
        phi = np.clip(.5+(cut-.5-coords[axis])/(2*width), 0, 1)
        for bounds, coefficient in [((a, cut), phi), ((cut, b), 1-phi)]:
            ix = intervals.copy()
            ix[axis] = bounds
            divide(ix, weight*coefficient)
    divide([(0, 58), (0, 54)], np.ones_like(x, float))
    assert len(shapes) == x.size
    field = np.zeros_like(x, float)
    order = np.zeros_like(field, bool)
    biggest = 0
    for step_no, (p, ix, vals) in enumerate(shapes):
        assert not order[p] and min(vals) > 0
        assert all(np.max(abs(a-z)) <= 5 for a, z in zip(ix, p))
        order[p] = True
        before = field[ix]
        field[ix] += vals
        assert np.all(before <= field[ix]) and field[ix].max() <= 1+1.e-12
        biggest = max(biggest, len(vals))
        if step_no % 19 == 0:
            # Verify exact literal endpoint status away from a thick cut.
            # Direct distance to *every* opposite state in a Chebyshev square.
            padded = np.pad(order, 5, mode='edge')
            tiles = np.lib.stride_tricks.sliding_window_view(padded, (11, 11))
            pure = np.all(tiles == order[..., None, None], axis=(-2, -1))
            close(field[pure], order[pure])
    close(field, 1.)
    assert biggest > 1
    print('XF53–55   exact endpoint and locality at', len(shapes),
          'moving leaves, maximum changed support', biggest)


def wall_cubic():
    # A single-lane field in a side-two volume. Evaluate the cubic coefficient
    # before and after the 4-lane correction, by exact incidence arithmetic.
    box = Box((2,)*4)
    target = box.p.index(((0, 0, 1, 1), 0, 1))
    signs = (1, 1, -1, -1)
    z = np.zeros((len(box.e), 4, 3), int)
    for j, idx in enumerate(box.paths[target][:3]):
        z[idx, 0, j] = signs[j]
    d = box.d.astype(int)
    h = box.hodge.astype(int)
    # h has four independent 2-by-2 blocks after a simultaneous permutation.
    hinv48 = 14*np.eye(len(h), dtype=int)-h
    assert np.array_equal(h @ hinv48, 48*np.eye(len(h), dtype=int))
    q48 = 48*np.eye(len(d), dtype=int)-d @ hinv48 @ d.T
    assert q48[target, target] == 34
    curl = box.allcurl.astype(int) @ z[:, 0]
    linear = q48 @ curl
    a = z[box.paths, 0]*np.array(signs)[None, :, None]
    quadratic = sum(np.cross(a[:, i], a[:, j]) for i, j in combinations(range(4), 2))
    assert np.nonzero(np.linalg.norm(quadratic, axis=1))[0].tolist() == [target]
    hpair = F(int((linear*quadratic).sum()), 48)
    assert hpair == F(17, 24)
    mix = [F(1, 2)]*3+[F(-1, 2)]
    signed = sum(c**3-c**2 for c in mix)
    assert signed == F(-3, 4) and signed*hpair == F(-17, 32)
    r = mixed(np.full(len(box.e), np.pi/2))
    s = mixed(np.full(len(box.p), np.pi/2))
    close(r[0, :, 0], np.asarray(mix, float))
    def energy(x):
        return sq(box.curvature(x)[1])/2
    def odd_price(t):
        q = t*z
        y = solve_map(box, q, r, s)
        return energy(y)-energy(q)
    for t in (.005, .0025, .00125):
        coeff = (odd_price(t)-odd_price(-t))/(2*t**3)
        assert abs(coeff+17/32) <= 3*t*t
    print('XF35,44   exact 4-lane wall cubic residual', signed*hpair)


def references():
    base = Path(__file__).resolve().parent
    equations = []
    links = 0
    for doc in sorted(base.glob('*.md')):
        src = doc.read_text()
        assert src.count(r'\[') == src.count(r'\]')
        assert src.count(r'\(') == src.count(r'\)')
        equations.extend(map(int, re.findall(r'\\tag\{XF(\d+)\}', src)))
        for link in re.findall(r'\]\(([^)]+)\)', src):
            if '://' not in link:
                assert (base / link.split('#')[0]).is_file(), (doc, link)
                links += 1
    assert sorted(equations) == list(range(1, 85))
    print('XF1–84    consecutive references and', links, 'local links')


def reverse():
    # Q8 with quaternion multiplication. Each free vertex has two labels.
    def prodq(a, b):
        p, q = a % 4, b % 4
        sign = (p == q != 0) or (p, q) in ((2, 1), (3, 2), (1, 3))
        return (p ^ q) | ((a ^ b ^ 4*int(sign)) & 4)
    def inv(a):
        return a if a % 4 == 0 else a ^ 4
    def chain(a, u, b):
        return prodq(prodq(a, u), inv(b))
    group = range(8)
    for a, b, c in product(group, repeat=3):
        assert prodq(a, prodq(b, c)) == prodq(prodq(a, b), c)
    assert prodq(1, 2) != prodq(2, 1)
    # Two differently oriented edges, each ending on a previously fixed point.
    boundary = [(3, 6), (1, 4)]
    output = [(7, 2), (5, 1)]
    pair = list(product(group, repeat=2))
    weights = (37, 5, 11, 13, 19, 7, 2, 3)
    def backward(g, mode):
        def read(j, i):
            flip = mode[j]
            fixed = boundary[j]
            left, right = (fixed, g) if j == 0 else (g, fixed)
            y = chain(left[i ^ flip], output[j][i ^ flip], right[i ^ flip])
            return chain(inv(left[i]), y, inv(right[i]))
        return [[read(j, i) for i in (0, 1)] for j in (0, 1)]
    def price(g, obs):
        return math.prod(weights[chain(boundary[0][i], obs[0][i], g[i])] *
                         weights[chain(g[i], obs[1][i], boundary[1][i])]
                         for i in (0, 1))
    for mode in ((0, 0), (1, 1)):
        mass = F()
        fixed = (6, 5)
        orig = backward(fixed, mode)
        all_values = {price(g, orig) for g in pair}
        assert len(all_values) > 5
        denominator = sum(price(g, orig) for g in pair)
        images = set()
        for a in pair:
            obs = backward(a, mode)
            v = tuple(prodq(prodq(inv(a[i]), a[i ^ 1]),
                            prodq(inv(fixed[i ^ 1]), fixed[i]))
                      for i in (0, 1)) if mode[0] else (0, 0)
            shifted = tuple(prodq(a[i], v[i]) for i in (0, 1))
            images.add(shifted)
            assert price(a, obs) == price(shifted, orig)
            assert sum(price(g, obs) for g in pair) == denominator
            mass += F(price(a, obs), denominator)
        assert mass == 1 and len(images) == len(pair)
    # At a mixed point neither identity holds. Use a central positive edge weight
    # in a four-edge chain; the remaining free vertices give the convolution R*R.
    def R(a):
        return {0: 256, 4: 1}.get(a, 32)
    f = [sum(R(a)*R(prodq(inv(a), t)) for a in group) for t in group]
    excess = F()
    for t in group:
        terms = [f[a]*f[prodq(a, t)] for a in group]
        excess += F(sum(x*x for x in terms), sum(terms)**2)
    assert excess == F(36501616272883305594392404489970421893006129,
                       19681713638782808064478333690409386878211250)
    assert excess > 1
    # A three-edge nonabelian pilot law. The selector reads both copies.
    # One of the two sites is an anchor, the other has a conditional Gibbs law.
    def cap(x):
        return {0: 7, 4: 0}.get(x, 1)
    hats = np.array([[math.prod(cap(prodq(x, inv(y))) for x, y in zip(p, h))
                      for h in pair] for p in pair], dtype=np.int64)
    assert np.all(hats.sum(axis=0) == 13**2)
    y0 = [(7, 2), (1, 6), (5, 1)]
    def law(field):
        weight = np.zeros((64, 64), dtype=np.int64)
        prob = np.zeros_like(weight)
        for i, a in enumerate(pair):
            for j, b in enumerate(pair):
                path = [boundary[0], a, b, boundary[1]]
                transformed = [chain(path[k][q], field[k][q], path[k+1][q])
                               for k, q in product(range(3), range(2))]
                weight[i, j] = math.prod(weights[v] for v in transformed)
                prob[i, j] = 1+sum(transformed)
        assert int(prob.max()) < 64 and int(prob.min()) > 0
        normal = int(weight.sum())*64*13**2
        mesh = [hats @ (weight*prob).sum(axis=1), hats @ (weight*(64-prob)).sum(axis=0)]
        assert sum(int(a.sum()) for a in mesh) == normal
        conditional = [weight.sum(axis=1), weight.sum(axis=0)]
        assert all(np.all(a > 0) for a in conditional)
        def at(i, j):
            return [(F(int(mesh[k][idx]), normal),
                     F(int(weight[i, j]), int(conditional[k][idx])))
                    for k, idx in enumerate((i, j))]
        return at
    at_y = law(y0)
    assert sum(u*v for i, j in product(range(64), repeat=2) for u, v in at_y(i, j)) == 1
    for i in range(0, 64, 4):
        j = (11*i+5) % 64
        path = [boundary[0], pair[i], pair[j], boundary[1]]
        def reversed_edge(k, q):
            a, b = path[k:k+2]
            lifted = chain(a[q ^ 1], y0[k][q ^ 1], b[q ^ 1])
            return chain(inv(a[q]), lifted, inv(b[q]))
        field = [tuple(reversed_edge(k, q) for q in (0, 1)) for k in range(3)]
        assert law(field)(i, j) == at_y(i, j)
    print('Anchor     Q8 joint grid/anchor law, 8192 weighted states,',
          '32 inverse marginal/conditional pairs')
    # A rank-one time shift on a genuine quadratic-energy graph.
    x = F(11, 13)
    y = F(4, 9)
    u = F(7, 17)
    j = (1-x*u)*(1-y*u)-x*u*y*u
    assert j == 1-(x+y)*u > 0
    print('XF61–69   128 free Gibbs changes and mixed four-edge excess',
          f'{float(excess):.8f}, rank-one determinant')


def models():
    assert F(4, 3)**3 == F(64, 27)
    for c in [1, 3]:
        # Oscillator magnetic affinity bound for compact U(1), or three copies.
        v = lambda j: 1/math.tanh(math.pi*j/32)
        affinity_sq = (4*v(1)*v(3)/(v(1)+v(3))**2)**c
        assert 0 < affinity_sq < (.76 if c == 1 else .44)
    energies = [2*k*math.asinh(math.sin(math.pi/k)) for k in (24, 128, 4096)]
    assert abs(energies[-1]-2*math.pi) < 2.e-6
    assert energies[0] < energies[1] < energies[2]
    assert energies[-1]/1024 < .007
    assert (1+F(1, 2))*(1+F(1, 8)) > (1+F(1, 4))**2
    assert 2-40*F(1, 20) == 0
    assert F(1, 2**12) < F(1, 2**6)
    assert abs(8*math.sin(math.pi/4)**2-4) < 2.e-15
    x, y, a, b = map(F, (1, 4, 3, 7))
    assert (a+b)*(a*x*x+b*y*y)-(a*x+b*y)**2 == a*b*(x-y)**2 > 0
    assert 4*math.sin(math.pi/(2**18))**2 < 1.e-7/18
    print('XF71–74   compact circle, three Maxwell colors, aspect ratios,',
          'thermal convexity and two UV modes')


def main():
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    rng = np.random.default_rng(173)
    extension(rng)
    gauge_chart(rng)
    hodge(rng)
    positive_bound(rng)
    wall_cubic()
    scales()
    mesh()
    anchors()
    gates()
    reverse()
    models()
    references()
    if '--lean' in sys.argv:
        lean()
    print('PASS independent finite checks. No sampled ensemble or continuum claim.')


if __name__ == '__main__':
    main()

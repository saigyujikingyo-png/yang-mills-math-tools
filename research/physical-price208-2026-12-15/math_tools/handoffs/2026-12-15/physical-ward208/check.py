"""NH208. Deterministic algebra and quadrature only, offline, no chain generation."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

for _thread_flag in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_thread_flag] = "1"

import numpy as np


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Lean -- Mathlib cache missing"
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    axioms = re.findall(r"'Ward208\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms.extend((key, "") for key in re.findall(
        r"'Ward208\.(\w+)' does not depend on any axioms", proc.stdout))
    src = path.read_text()
    declarations = re.findall(r"^theorem (\w+)", src, flags=re.MULTILINE)
    prints = re.findall(r"^#print axioms (\w+)", src, flags=re.MULTILINE)
    assert len(set(declarations)) == len(declarations) == len(axioms) == 54
    assert declarations == prints
    assert sorted(declarations) == sorted(k for k, _ in axioms)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in axioms)
    print("Lean 4.32.0 checked declarations", len(axioms))


def close(a, b, tol=2.e-9):
    assert np.allclose(a, b, rtol=tol, atol=tol), np.max(abs(np.asarray(a)-np.asarray(b)))


def positive(a, tol=2.e-9):
    close(a, a.T, tol)
    assert np.linalg.eigvalsh(a)[0] >= -tol


def unit(rng, *shape):
    v = rng.normal(size=(*shape, 4))
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def mul(x, y):
    a, b = x[..., :1], y[..., :1]
    c, d = x[..., 1:], y[..., 1:]
    return np.concatenate((a*b-(c*d).sum(-1, keepdims=True),
                           a*d+b*c+np.cross(c, d)), axis=-1)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def lattice(shape):
    positions = list(product(*(range(v) for v in shape)))
    dims = len(shape)

    def move(x, i):
        return x[:i]+((x[i]+1) % shape[i],)+x[i+1:]

    links = [(a, i) for a in positions for i in range(dims)]
    lookup = {k: j for j, k in enumerate(links)}
    key = lambda a, i: lookup[(a, i)]
    plaquettes = []
    for a, i in links:
        for j in range(i+1, dims):
            plaquettes.append([key(a, i), key(move(a, i), j), key(move(a, j), i), key(a, j)])
    return positions, links, plaquettes, move



def files():
    here = Path(__file__).resolve().parent
    doc = (here/'README.md').read_text()
    tags = re.findall(r"\\tag\{NH(\d+)\}", doc)
    assert tags == list(map(str, range(1, 54))), tags
    links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", doc)
    assert '../physical-price208/INPUT.md' in links
    for link in links:
        assert (here/link).is_file(), link
    assert doc.count(r'\[') == doc.count(r'\]') == len(tags)
    assert doc.count(r'\(') == doc.count(r'\)')
    assert doc.count('{') == doc.count('}')
    print("NH equations in order", len(tags), "local links", len(links))


def imag(z):
    return np.concatenate((np.zeros_like(z[..., :1]), z), axis=-1)


def spin(x, y):
    return mul(mul(x, y), inv(x))


def exp_quat(z):
    t = np.linalg.norm(z, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), z*np.sinc(t/np.pi)), axis=-1)


def weights(m, first):
    i = np.arange(1, m+1)
    if first:
        w = 1/(m*(2*np.maximum.outer(i, i)-1))
        return w, np.full(m, 1/m)
    return np.full((m, m), 1/m**2), (2*i-1)/m**2


def su2():
    # The z variables at one site use its six outgoing links. Compute the
    # drift in aligned coordinates and differentiate along ORIGINAL g slots.
    rng = np.random.default_rng(208121)
    pos, links, faces, move = lattice((6, 6, 6))
    src = np.array([pos.index(a) for a, i in links])
    dst = np.array([pos.index(move(a, i)) for a, i in links])
    n = len(links)
    directions = np.eye(3)
    basis = imag(directions)
    eps = 1.3e-5
    errors, scores, brackets, wrong, lifts, action = [], [], [], [], [], []

    def frames(g):
        out = np.zeros((len(g)+1, *g.shape[1:]))
        out[0, ..., 0] = 1
        for j, h in enumerate(g):
            out[j+1] = mul(out[j], h)
        return out

    def aligned(g, x):
        h = frames(g)
        return mul(mul(h[:, src], x), inv(h[:, dst]))

    for m, beta in product((1, 2, 4, 6), (.45, 2., 7.)):
        # Fixed test inputs, not Wilson-distributed.
        x, g = unit(rng, m+1, n), unit(rng, m, len(pos))
        h = frames(g)
        z = aligned(g, x)
        site = int(rng.integers(len(pos)))
        left = np.flatnonzero(src == site)
        right = np.flatnonzero(dst == site)
        p = np.concatenate((x[:, left], inv(x[:, right])), axis=1)
        ngh = np.r_[dst[left], src[right]]
        g0 = g[:, site]
        other = h[:, ngh]

        def local(gs):
            return mul(mul(frames(gs)[:, None], p), inv(other))

        def force(zs):
            vel = mul(basis[:, None, None, :], zs[None, 1:])
            return -beta*np.sum(vel*zs[None, :-1], axis=(2, 3)).T

        def deriv(gs, i, a, f):
            v = spin(inv(frames(gs)[i]), imag(a))[1:]
            gp, gn = gs.copy(), gs.copy()
            gp[i] = mul(exp_quat(eps*v), gs[i])
            gn[i] = mul(exp_quat(-eps*v), gs[i])
            return (f(gp)-f(gn))/(2*eps)

        def log_weight(gs):
            yp = mul(mul(gs[:, None], p[1:]), inv(g[:, ngh]))
            return beta*np.sum(yp*p[:-1])

        z0 = local(g0)
        close(z0, np.concatenate((z[:, left], inv(z[:, right])), axis=1))
        sigma = force(z0)
        ward = np.sum(mul(basis[:, None], z0[0])*z0[1], axis=(1, 2))
        close(beta*ward, sigma[0])
        for j, a in product(range(m), range(3)):
            scores.append(abs(deriv(g0, j, directions[a], log_weight)+sigma[j, a]))

        # Commutator tested on all partial products, including i=j and i>j.
        def field(gs, j, a):
            v = mul(imag(a), frames(gs))
            v[:j+1] = 0
            return v

        for i, j in product(range(m), repeat=2):
            a, b = rng.normal(size=(2, 3))
            ab = deriv(g0, i, a, lambda u: field(u, j, b))
            ba = deriv(g0, j, b, lambda u: field(u, i, a))
            brackets.append(np.max(abs(ab-ba+field(g0, max(i, j), 2*np.cross(a, b)))))

        for first in (False, True):
            w, q = weights(m, first)
            t = rng.normal(size=3)
            t /= np.linalg.norm(t)

            def vector(gs):
                return q[:, None]*t+np.cross(t, w.T @ force(local(gs)))/2

            v = vector(g0)
            div = sum(deriv(g0, j, a, vector)[j, k] for j in range(m)
                      for k, a in enumerate(directions))
            errors.append(abs((v*sigma).sum()-div))
            wrong.append(abs(((2*q[:, None]*t-v)*sigma).sum()+div))
            close(np.sum(v*t), 1.)
            close(np.sum(v*v), q@q+np.sum((v-q[:, None]*t)**2))
            # Conditional mean of gradients can be tested with any row,
            # regardless of the normalization of the test function.
            grad = rng.normal(size=(m, 3))
            et = np.sum(v, axis=0)
            close(np.sum(grad*v)-et@grad.mean(0), np.sum((grad-grad.mean(0))*(v-et/m)))

        # Simultaneously change the raw spatial links and temporal links.
        # With b_m=0 the upper slice AND the total transport must stay fixed.
        if m < 2:
            continue
        b = rng.normal(size=(m+1, len(pos), 3))
        b[[0, -1]] = 0
        dv = spin(inv(h[:-1]), imag(np.diff(b, axis=0)))[..., 1:]
        w = rng.normal(size=z.shape)
        w -= (w*z).sum(-1, keepdims=True)*z
        w[[0, -1]] = 0
        a = w-mul(imag(b)[:, src], z)+mul(z, imag(b)[:, dst])
        raw = mul(mul(inv(h[:, src]), a), h[:, dst])
        vx = mul(raw, inv(x))[..., 1:]
        close(np.sum(vx*vx)+np.sum(dv*dv), np.sum(a*a)+np.sum(np.diff(b, axis=0)**2))
        f0, f1, f2, f3 = np.array(faces).T

        def potential(y):
            e = np.sum(y[:-1]*y[1:])
            mag = np.sum(mul(y[:, f0], y[:, f1])*mul(y[:, f3], y[:, f2]))
            return e+mag

        def lifted(t):
            gp = mul(exp_quat(t*dv), g)
            xp = mul(exp_quat(t*vx), x)
            seen = aligned(gp, xp)
            return seen, frames(gp)[-1], potential(seen)

        vpos, vneg = lifted(eps), lifted(-eps)
        lifts.append(np.max(abs((vpos[0]-vneg[0])/(2*eps)-w)))
        lifts.append(np.max(abs((vpos[1]-vneg[1])/(2*eps))))
        ap = (potential(z+eps*w)-potential(z-eps*w))/(2*eps)
        action.append(abs((vpos[2]-vneg[2])/(2*eps)-ap))
    assert max(scores+brackets+errors) < 3.e-7
    assert max(lifts) < 1.e-6 and max(action) < 5.e-5
    assert max(wrong) > .5
    print('SU2 NH1-8,19-24. Scores', len(scores), max(scores),
          'brackets', len(brackets), max(brackets), 'weighted divergences',
          len(errors), max(errors), 'wrong sign', max(wrong),
          'lift errors', max(lifts), 'Wilson derivatives', len(action), max(action))


def batching():
    exact, schedules = 0, []
    # Exact rational shell and two-coordinate score second moments.
    for m, first in product(range(1, 27), (False, True)):
        w = [[F(1, m*(2*max(i, j)-1) if first else m*m)
              for j in range(1, m+1)] for i in range(1, m+1)]
        h = sum(F(1, 2*i-1) for i in range(1, m+1))
        rows = [sum(row) for row in w]
        q = [sum(w[i][j] for i in range(k+1) for j in range(k+1) if max(i,j)==k)
             for k in range(m)]
        norm = sum(sum(a*a for a in row) for row in w)
        assert sum(q) == sum(rows) == 1
        assert sum(a*a for a in rows) <= m*norm
        assert norm == (h/m**2 if first else F(1, m*m))
        assert sum(a*a for a in q) == (F(1, m) if first else F(4*m*m-1, 3*m**3))
        for beta in (F(1, 4), F(5), F(40)):
            r = F(m+1)
            q0 = 3*beta*sum(a*a for a in rows)*m*m
            use = m + 3*beta*norm*m*m
            if first:
                assert use+r+q0/r <= m+r+6*beta*h
                assert 1+q0/r**2 <= 1+3*beta*h*m/r**2
            exact += 1
    # Envelope recurrence of the actual schedule. The upper harmonics
    # 1+log m bound both the energy and the next conditional second moment.
    for d, beta, p in product((2**20, 2**26+9, 2**34-13), (1., 6., 12.), (4, 9, 18)):
        l = math.log(2*d)
        q = math.ceil(12*(1+beta))
        reserve = math.ceil(24*(p+5)*(1+beta)*l)
        assert 2*reserve <= d
        r, left, cost = d, 1., 0.
        while r >= 2*reserve:
            m = r//2
            r1 = r-m
            c = 3*beta*(1+math.log(m))
            rem = (r1*r1+c*m)*left/(r*r)
            bill = (m+c)*left/(r*r)
            assert bill+rem/r1 <= (1+1.e-12)*(left/r+2*c*left/(r*r))
            cost += bill
            left, r = rem, r1
        k = r//q-1
        cost += 2*left/q*(1-4.**(-k))/(1-.25)
        m = r-k*q
        assert q <= m < 2*q
        # Verify the small tail in log coordinates, even below float range.
        last_log = math.log(left)-k*math.log(4)
        assert math.log(12/m)+last_log <= -p*math.log(d)
        cost += math.exp(last_log)/m
        assert cost*d >= 1
        ratio = (cost*d-1)*d/((1+beta)*l*l)
        assert ratio <= 1000*(p+5)**2
        schedules.append((ratio, cost*d))
    # Sphere quadrature for NH4 single-site bound and the N^{-2} scaling.
    states = 0
    for beta, length in product((.5, 2., 10., 70.), (.1, 1., 3., 6.)):
        t = np.pi*np.arange(1, 401)/401
        k = beta*length
        p = np.sin(t)**2*np.exp(k*(np.cos(t)-1))
        p /= p.sum()
        val = k*k*p @ np.sin(t)**2/3
        close(val, k*p @ np.cos(t))
        assert val <= 6*beta
        states += 1
    print("NH4-13 exact moment cases", exact, "sphere tilts", states, "schedules",
          len(schedules), "largest bound divided by nominal small parameter", max(schedules)[0])


def filters():
    rng = np.random.default_rng(208099)
    cases, waves, spectral, ng = 0, [], 0, 0
    for z in (0., .002, .08, .35, .93, 1., 3., 11.):
        for N, J in product((32, 64, 128, 192), (4, 16, 34)):
            a = J/16
            t = np.exp(-a/N)
            q = (1+t*t-2*t*np.cos(a*np.sqrt(z)))/((1-t)**2*(1+N*N*z))
            u = (1-np.exp((-1/N+1j*np.sqrt(z))*a))/((1-t)*(1-1j*N*np.sqrt(z)))
            close(q, abs(u)**2)
            b = ((1+t)/(1-t))**2
            assert 1-1.e-9 <= q*(1+N*N*z) <= b+1.e-9
            spectral += 1

    # Gaussian scalar generator on linear functions in whitened coordinates.
    # Active-only drift B_s has zero modes on the full space.
    for n, s, rep in product((24, 32), (5, 8, 10), range(6)):
        N = 8*n
        h = rng.uniform(-.75, .75, n-1)
        M = np.diag(1+rng.uniform(.1, 1., n)+np.r_[0., abs(h)] + np.r_[abs(h), 0.])
        M += np.diag(h, 1)+np.diag(h, -1)
        lam, v = np.linalg.eigh(M)
        R = (v*np.sqrt(lam))@v.T
        first = np.zeros((n, 2))
        first[:2] = np.eye(2)
        c = np.linalg.solve(R, first)
        B = R[:, :s]@R[:, :s].T
        t, w = np.linalg.eigh(B)
        t = t.clip(0.)
        eye = np.eye(n)
        qp = c.T @ np.linalg.solve(eye+N*N*B, c)
        full = c.T @ np.linalg.solve(eye+N*N*M, c)
        positive(qp-full)
        opt = N*N*R[:s] @ np.linalg.solve(eye+N*N*B, c)
        rem = c-R[:, :s] @ opt
        close(qp, rem.T@rem+opt.T@opt/N**2)
        J = s-2
        a = J/16
        beta = np.exp(-a/N)
        b = ((1+beta)/(1-beta))**2
        filt = (1+beta**2-2*beta*np.cos(a*np.sqrt(t)))/(1-beta)**2/(1+N*N*t)
        phi = (w*filt)@w.T@c
        positive(c.T@phi-qp, 1.e-7)
        positive(c.T@phi-phi.T@(eye+N*N*B)@phi/b, 1.e-8)
        positive(b*full+13*81*N*N*a**4*16.**(-J)/b*np.eye(2)-qp)
        for time in (a*.5, a):
            f = (w*np.cos(time*np.sqrt(t)))@w.T@c
            dx = R@f
            close(dx[:s], ((np.linalg.eigh(M[:s, :s])[1] *
                            np.cos(time*np.sqrt(np.linalg.eigvalsh(M[:s, :s])))) @
                           np.linalg.eigh(M[:s, :s])[1].T @ first[:s]))
            assert np.linalg.norm(dx[s-1], 2) <= 4.**(-J)+2.e-12
            assert np.linalg.norm(dx[s:], 2) <= 9*time*time*4.**(-J)+2.e-12
            waves.append(np.linalg.norm(dx[s:], 2))
        cases += 1
    for q in range(1, 32):
        t = F(1, q*q)
        for j in range(31):
            l = F(j, 7)
            num = (1+t+l)*(t*(1+l)+l)-(1+l)*(t+l)
            assert num == t*(t+2*l+t*l+l*l) >= 0
            assert 1/(t+l/(1+l)) <= 1/(t+l)+1
            z = F(j, 30)
            a = 1-F(1, q+1)
            assert 1+a*a-2*a*(2*z-1) == (1-a)**2+4*a*(1-z)
            assert F(1, 3)-z/12-6*F(1, 36) >= F(1, 12)
            ng += 1
    print("NH14-18 waves", len(waves), "active inverses", cases, "scalar transforms",
          spectral, "NG rational triples", ng)


def orbit():
    # Finite Q8 on one spatial loop. The averaged label is its conjugacy class.
    # Rebuild the likelihood as a sum over all time keys at a fixed endpoint.
    group = np.vstack((np.eye(4), -np.eye(4)))
    conj = spin(group[:, None], group[None, :])
    index = np.argmax(conj@group.T, axis=2)
    orbitals = np.zeros((8, 8))
    for row in index:
        orbitals[np.arange(8), row] += 1/8
    close(orbitals@orbitals, orbitals)
    cases, gaps, cost = 0, [], []
    for beta, h, x in product((.2, .8, 1.8), (2, 4, 7), range(8)):
        magnetic = np.exp(.37*beta*group[:, 0])
        raw = np.exp(beta*(group @ group.T))*magnetic
        step = raw @ orbitals
        close(step, np.mean([raw[:, perm] for perm in index], axis=0))
        future = np.linalg.matrix_power(step, 2*h+1)[:, x]
        close(orbitals@future, future)
        source = np.sqrt(beta)*(group@np.eye(4)[(x+1)%4])
        joint = raw[x, :, None]*np.linalg.matrix_power(raw, h-1)*future[None, :]
        joint /= joint.sum()
        c = source-joint.sum(1)@source
        real = joint@orbitals
        original = raw[x, :, None]*np.linalg.matrix_power(step, h-1)*future[None, :]
        close(real, original/original.sum())
        c_z = c@joint/joint.sum(0)
        c_x = c@real/real.sum(0)
        close(orbitals@c_x, c_x)
        b = np.sum(joint.sum(0)*c_z**2)
        m = np.sum(real.sum(0)*c_x**2)
        gap = (joint.sum(0)@(c_z-c_x)**2)
        close(b-m, gap)
        gaps.append(gap)
        ratio = joint / real
        g = np.max(np.abs(np.log(ratio)))
        assert gap <= 4*beta*(np.exp(2*g)-1)**2+1.e-14
        # Endpoint-conditional inverse split in finite independent fibers.
        direct, centered = 0., 0.
        for j in range(8):
            p = joint[:, j]
            a = np.sqrt(p/p.sum())
            B = np.diag(np.arange(1, 9))
            H = (np.eye(8)-np.outer(a, a))@B@(np.eye(8)-np.outer(a, a))
            invH = np.linalg.inv(np.eye(8)+(3*h+1)**2*H)
            d, dc = a*c, a*(c-c_z[j])
            direct += p.sum()*(d @ invH @ d)
            centered += p.sum()*(dc @ invH @ dc)
        close(direct, b+centered)
        cost.append(centered)
        cases += 1
    assert max(gaps) > 1.e-4 and max(cost) > 1.e-6
    print('NH19,25-27 finite group endpoints', cases, 'largest alignment surplus',
          max(gaps), 'interior term', max(cost))


def gauss(x, src, dst, nv):
    n = len(x)
    M = np.zeros((n, 4, nv, 3))
    basis = np.eye(4)[1:]
    M[np.arange(n), :, src] = mul(basis[None, :, :], x[:, None, :]).transpose(0, 2, 1)
    M[np.arange(n), :, dst] = -mul(x[:, None, :], basis[None, :, :]).transpose(0, 2, 1)
    return M.reshape(4*n, -1)


def metrics():
    rng = np.random.default_rng(208107)
    failures, bills, zero, corners = [], [], [], 0
    # Dirichlet kinetic form versus the full rank space-time Schur complement.
    # Eight vertices, four active links per vertex counted both ways.
    n = 8
    a = np.arange(n)
    src, dst = np.r_[a, a], np.r_[(a+1)%n, (a+3)%n]
    nv, ne = 3*n, 4*len(src)
    for r, rep in product((3, 4, 6, 9), range(5)):
        nc = r-1
        diff = np.eye(r, nc)-np.eye(r, nc, k=-1)
        dt = np.kron(diff, np.eye(nv))
        dg = dt.T@dt
        G = np.zeros((nc*ne, nc*nv))
        w = rng.normal(size=nc*ne)
        b0 = np.zeros(nc*nv)
        ell = 20.
        cut = []
        for k in range(nc):
            x = unit(rng, len(src))
            if not rep and not k:
                x[:] = np.eye(4)[0]
            I = slice(k*ne, (k+1)*ne)
            J = slice(k*nv, (k+1)*nv)
            g = gauss(x, src, dst, n)
            u, t, v = np.linalg.svd(g, full_matrices=False)
            cut.append(t.min() <= 1/np.sqrt(ell))
            if not cut[-1]:
                b0[J] = v.T@((u.T@w[I])/t)
            G[I, J] = g
            # Gauge-invariant box test, including a reducible field.
            z = unit(rng, n)
            y = mul(mul(z[src], x), inv(z[dst]))
            close(np.linalg.svd(gauss(y, src, dst, n), compute_uv=False), t)
            corners += 1
        K = np.eye(nc*ne)+G@np.linalg.solve(dg, G.T)
        A = dg+G.T@G
        bs = np.linalg.solve(A, G.T@w)
        def cost(b):
            return np.sum((w-G@b)**2)+np.sum((dt@b)**2)
        m0 = cost(bs)
        close(m0, w@np.linalg.solve(K, w))
        close(m0, w@(w-G@bs))
        h = rng.normal(size=nc*ne)
        f = (G.T@h).reshape(nc, nv)
        tail = np.vstack((np.cumsum(f[::-1], axis=0)[::-1], np.zeros((1, nv))))
        close(h@K@h, h@h+np.sum((tail-tail.mean(0))**2))
        close(tail[:-1]-tail[1:], f)
        err = b0-bs
        l, U = np.linalg.eigh(A)
        assert l.min() > 0 and l.max() <= 16+1.e-10
        assert err@err <= (ell+r*r*max(cut))*m0
        close(cost(b0), m0+err@A@err)
        # Independent constrained minimization via the saddle point system.
        eye = np.eye(len(w))
        hess = np.block([[dg, G.T], [G, -eye]])
        saddle = np.linalg.solve(hess, np.r_[np.zeros(len(bs)), w])
        close(saddle[:len(bs)], bs)
        close(-w@saddle[len(bs):], m0)
        dtinv = np.kron(np.linalg.inv(diff.T@diff), np.eye(nv))
        close(np.linalg.inv(K), np.eye(len(w))-G@np.linalg.solve(A, G.T))
        close(dtinv, np.kron(np.minimum.outer(np.arange(1, r), np.arange(1, r)) -
                             np.outer(np.arange(1, r), np.arange(1, r))/r, np.eye(nv)))
        for d in (1, 2, 5, 11, 23):
            u = np.arcsin(np.sqrt(l)/4)
            p = np.sin((2*d+1)*u)/((2*d+1)*np.sin(u))
            q = (1-p)/l
            bd = b0-U@(q*(U.T@(A@b0-G.T@w)))
            close(bd-bs, U@(p*(U.T@err)))
            assert np.max(l*p*p) <= 16/(2*d+1)**2+1.e-14
            val = cost(bd)
            upper = 16*(ell+r*r*max(cut))/(2*d+1)**2*m0
            assert m0-1.e-8 <= val <= m0+upper+1.e-8
            failures.append(val-m0)
            bills.append((val-m0)/upper)
        zero.append(max(cut))
    assert any(zero) and not all(zero)
    # Weighted elliptic identity: finite graph analogue of the cutoff proof.
    cuts = 0
    for n0 in range(3, 33):
        B = rng.normal(size=(2*n0, n0))
        B -= B.mean(1, keepdims=True)
        K = B.T@B
        S = rng.normal(size=n0)
        nu = F(1, n0*n0)
        f = np.linalg.solve(np.eye(n0)+K/float(nu), S)
        close(f@S, f@f+np.sum((B@f)**2)/float(nu))
        # On an actual weighted graph the product identity holds edgewise.
        a = rng.uniform(.3, 2., size=n0-1)
        g = np.diff(np.eye(n0), axis=0)
        g *= a[:, None]
        f = np.linalg.solve(np.eye(n0)+g.T@g/float(nu), S)
        chi = rng.uniform(size=n0)
        z = np.max(abs(S))
        assert np.max(abs(f)) <= z+1.e-10
        dx = g@f
        lhs = np.sum((dx*chi[:-1])**2+(dx*chi[1:])**2)/2
        rhs = 2*float(nu)*z**2*np.sum(chi**2)+4*z*z*np.sum((g@chi)**2)
        assert lhs <= rhs
        cuts += 1
    for m in (8, 16, 32, 64, 128):
        diff = np.eye(m, m-1)-np.eye(m, m-1, k=-1)
        u = np.sin(np.arange(1, m)*np.pi/m)
        lam = 4*np.sin(np.pi/(2*m))**2
        close((diff.T@diff)@u, lam*u)
        for l in (1., 2., 4., 8.):
            bs = np.linalg.solve(diff.T@diff+l*np.eye(m-1), l*u)
            close((l*np.sum((u-bs)**2)+np.sum((diff@bs)**2))/(l*(u@u)), lam/(lam+l))
    print('NH20-21,28-35 Gauss singular spectra', corners, 'metric tests', len(failures),
          'with weak block', sum(zero), 'max excess/bound', max(bills), 'graph cuts', cuts)


def controls():
    # Odd periodic observable, exactly linear on the chosen central interval.
    # A C1 transition suffices for the finite one-angle integration by parts.
    N = 8192
    t = np.pi*(2*np.arange(N)/N-1.)
    a = np.pi/3
    u = np.clip((abs(t)-a)/(np.pi-a), 0., 1.)
    h = t*(1-3*u*u+2*u**3)
    hp = 1-3*u*u+2*u**3 + abs(t)*(-6*u+6*u*u)/(np.pi-a)
    for beta in (1., 2., 4., 7., 14., 35., 65.):
        # Positive Fourier multipliers for the additional paths of a cycle.
        coeff = np.exp(beta*(np.cos(t)-1))
        fourier = np.fft.rfft(np.roll(coeff, N//2)).real/N
        assert min(fourier) >= -1.e-13
        path = N*np.roll(np.fft.irfft(fourier**3, n=N), N//2)
        assert np.min(path) >= -1.e-13
        p = coeff*path
        assert p.sum()/path.sum()+1.e-14 >= coeff.mean()
        p /= p.sum()
        assert p[np.abs(t) > a].sum() <= np.exp(-beta/2)/coeff.mean()+1.e-13
        close(p@h, 0.)
        assert abs(p@(hp-1)) <= np.max(abs(hp-1))*p[np.abs(t)>a].sum()+1.e-10
        if beta >= 35:
            assert p@hp > .999
    tests, values, limits = 0, [], []
    for N, mu, frac in product((16, 24, 48, 96, 160), (0., .003, .08, .7, 2.),
                                (1/4, 1/3, .42)):
        r = int(N*frac)
        A = (2+mu*mu)*np.eye(N-1)-np.eye(N-1, k=1)-np.eye(N-1, k=-1)
        C = np.linalg.inv(A)
        z = 2*np.arcsinh(mu/2)
        def hs(k):
            return np.sinh(k*z)/np.sinh(z) if z else k
        M, M1 = C[0, -1], C[0, r-1]**2/C[r-1, r-1]
        close(M, 1/hs(N))
        close(M1, hs(N-r)/(hs(r)*hs(N)))
        D = A[:r-1, :r-1]
        gh = np.linalg.inv(D)
        J = np.linalg.solve(np.eye(r-1)+N*N*D, gh)[0, 0]
        k = np.arange(1, r)
        lam = mu*mu+4*np.sin(np.pi*k/(2*r))**2
        close(J, (2/r)*np.sum(np.sin(np.pi*k/r)**2/lam/(1+N*N*lam)))
        assert J <= (2/r)*np.sum(1/(1+4*(N*k/r)**2))+1.e-11
        assert M1 <= 1/r+1.e-11 and M <= 1/N+1.e-11
        full = np.linalg.solve(np.eye(N-1)+N*N*A, C)[0, 0]
        assert full <= M1+J+1.e-11
        # Reconstruct the endpoint-frozen response directly in the full
        # Gaussian measure, including every frozen zero mode.
        mask = np.diag(np.arange(1, N)<r)
        raw = np.linalg.solve(np.eye(N-1)+N*N*mask@A, C)[0, 0]
        raw2 = (C@np.linalg.inv(np.eye(N-1)+N*N*A@mask))[0, 0]
        close(raw, M1+J)
        close(raw2, M1+J)
        values.append((M1+J)*N)
        tests += 1
    for d in (64, 512, 4096, 32768):
        square = 2*d*np.arcsinh(np.sin(np.pi/d))
        elongated = 2*d*np.arcsinh(np.sin(np.pi/(d*d)))
        limits.append((square, elongated))
    assert abs(limits[-1][0]-2*np.pi) < 3.e-8 and limits[-1][1] < .001
    print('NH36 one-angle Fourier tests', 7, 'NH37 pinned oscillators', tests,
          'largest N*Qfixed', max(values), 'last two normalized wave energies', limits[-1])



def intervals():
    rng = np.random.default_rng(208408)
    errors, count = [], 0
    # Six outgoing covariants at a vertex. All other terms in the action
    # are independent of this joint variation. Four magnetic staples for y.
    for r in (3, 5, 8):
        for j in range(r-1):
            for k in range(j+1, r):
                slots = unit(rng, r+1, 6)
                mag = unit(rng, 4).sum(0)
                i = j+1 if k > j+1 else (j if j else k+1)
                assert 0 < i < r

                def act(q, y):
                    s = slots.copy()
                    s[i, 0] = y
                    s[j+1:k+1] = mul(q, s[j+1:k+1])
                    return np.sum(s[1:]*s[:-1])+y@mag

                E = np.eye(4)
                d = np.array([[[[act(a*q, b*y) for y in E] for q in E]
                               for b in (1., -1.)] for a in (1., -1.)])
                w = (d[0, 0]-d[0, 1]-d[1, 0]+d[1, 1])/4
                a = (d[0, 0]+d[0, 1]-d[1, 0]-d[1, 1])[:, 0]/4
                b = (d[0, 0]-d[0, 1]+d[1, 0]-d[1, 1])[0, :]/4
                c = np.mean(d)
                close(w@w.T, np.eye(4))
                assert np.linalg.norm(a) <= 11 and np.linalg.norm(b) <= 5
                for _ in range(6):
                    q, y = unit(rng, 2)
                    errors.append(abs(act(q, y)-q@w@y-a@q-b@y-c))
                count += 1
    assert max(errors) < 1.e-11
    print('NH38-40 interval/edge pairs', count, 'four-vector reconstructions',
          len(errors), max(errors))


def incidence(n, pairs):
    B = np.zeros((n, len(pairs)))
    for edge, (j, k) in enumerate(pairs):
        B[j, edge], B[k, edge] = 1., -1.
    return B


def sparse_late(rng, D):
    pairs = []
    for _ in range(24):
        pairs.extend((min(i, j), max(i, j)) for i, j in enumerate(rng.permutation(D))
                     if i != j)
    B = incidence(D, pairs)
    assert np.max(np.sum(np.abs(B), axis=1)) <= 48
    lap = B@B.T
    lam = np.linalg.eigvalsh(lap)
    assert lam[1] >= 3/32
    R = B.T@np.linalg.pinv(lap, hermitian=True)
    close(B@R, np.eye(D)-1/D)
    close(R.T@R, np.linalg.pinv(lap, hermitian=True))
    assert 1/lam[1] <= 32/3
    return pairs, R


def five(sig, t):
    # Four zero-divergence batches followed by a constant correction.
    # Return the time profiles separately, checking their exact reconstruction.
    u = np.zeros_like(sig)
    cols, values = [], []
    for j, I in enumerate(np.array_split(np.arange(len(sig)), 5)):
        m = len(I)
        base = np.zeros(len(sig))
        base[I] = 1/m
        if j == 4:
            u[I] = t/m
            cols.append(base)
            values.append(t)
            last = np.sum(sig[I]*u[I])
        else:
            err = np.cross(t, np.mean(sig[I], axis=0))/2
            q = np.zeros(len(sig))
            q[I] = (2*np.arange(1, m+1)-1)/m**2
            u[I] = q[I, None]*t+err/m
            cols.extend((q, base))
            values.extend((t, err))
            t = -err
    assert len(cols) == 9
    close(np.array(cols).T@values, u)
    return u, np.array(cols).T, last


def pair_bills():
    rng = np.random.default_rng(208509)
    assert math.e*(8*math.e)**3 / (2**20) < .03
    budgets, diverr, lifted = [], [], []
    # One vertex of an SU(2) Wilson strip, keeping its six adjacent time lines.
    for s, D, beta in ((7, 10, .13), (12, 17, .18), (15, 19, .21)):
        r = s+D
        x = unit(rng, r+1, 6)
        g = unit(rng, r)
        v = rng.normal(size=(s, 3))
        t = v.sum(0)
        basis = np.eye(3)
        def align(gs):
            h = np.zeros((r+1, 4))
            h[0, 0] = 1
            for j, q in enumerate(gs):
                h[j+1] = mul(h[j], q)
            return h, mul(h[:, None], x)

        def force(z):
            vel = mul(imag(basis)[:, None, None], z[None, 1:])
            return -beta*np.sum(vel*z[None, :-1], axis=(2, 3)).T

        h, z = align(g)
        sig = force(z)
        u, P, last = five(sig[s:], -t)
        close(u.sum(0), -t)
        assert P.shape == (D, 9)
        dense = [(j, k) for j in range(s) for k in range(s, r)]
        dense += [(j, k) for j in range(s, r) for k in range(j+1, r)]
        sparse, R = sparse_late(rng, D)
        thin = [(j, j+s) for j in range(s)]+[(j+s,k+s) for j,k in sparse]
        cost = np.r_[v, u]
        for new in (False, True):
            pairs = thin if new else dense
            I = incidence(r, pairs)
            def plan(sigma):
                u, _, _ = five(sigma[s:], -t)
                if new:
                    g1 = np.zeros_like(u)
                    g1[:s] = v
                    return np.r_[v, R@(g1+u)]
                return np.array([v[j]/D if j < s else (u[j-s]-u[k-s])/D for j,k in pairs])
            flow = plan(sig)
            close(I@flow, cost)
            # Differentiate the interval coefficient at every incident site.
            div = np.zeros(len(pairs))
            eps = 2.e-5
            for i in range(s, r):
                for j, axis in enumerate(basis):
                    a = spin(inv(h[i]), imag(axis))[1:]
                    gp, gm = g.copy(), g.copy()
                    gp[i] = mul(exp_quat(eps*a), gp[i])
                    gm[i] = mul(exp_quat(-eps*a), gm[i])
                    _, zp = align(gp)
                    _, zm = align(gm)
                    sp, sm = force(zp), force(zm)
                    der = (sp-sm)/(2*eps)
                    close(der[:i], 0.)
                    close(der[i+1:], 2*np.cross(axis, sig[i+1:]))
                    div += I[i]*(plan(sp)-plan(sm))[:, j]/(2*eps)
            contributions = (flow*(I.T@sig)).sum(1)-div
            residual = abs(contributions.sum()-np.sum(v*sig[:s])-last)
            diverr.append(residual)
            lifted.append(len(pairs))
            # The kinetic field of an anchored test is the sum of the
            # interval derivatives, with zero contribution at the endpoint.
            b = np.vstack((np.zeros(3), np.cumsum(I@flow, axis=0)))
            close(b[-1], 0.)
            close(b[1:-1], np.cumsum(cost, axis=0)[:-1])
            # Finite least-squares model of the projection formula.
            n = 10
            q = rng.normal(size=(n, len(pairs)))
            q /= np.linalg.norm(q, axis=0)
            if not new:
                q /= np.sqrt(r)
            H = q@q.T
            c = rng.normal(size=n)
            op = np.linalg.solve(np.eye(n)+r*r*H, c)
            trial = r*r*q.T@op
            close(c@op, np.sum((c-q@trial)**2)+trial@trial/r**2)
            h0 = rng.normal(size=(r, 3))
            if new:
                assert np.sum((I.T@h0)**2) <= 98*np.sum((h0-h0.mean(axis=0))**2)
            budgets.append(np.sum(contributions**2))
        close(R@(P@np.ones(9)), (R@P)@np.ones(9))
        assert np.sum((R@P)**2) <= (32/3)*np.sum(P**2)
    assert max(diverr) < 1.e-6
    print('NH41-50 dense/sparse pairs', sum(lifted), 'conditional divergence error',
          max(diverr), 'pair budgets tested', len(budgets))


def discrete_projection():
    # Noncommuting genuine weighted conditional projections. The common
    # fixed space includes constants, which are retained in the comparison.
    rng = np.random.default_rng(208016)
    errs, fixed = [], []
    for m, J0, N in product((6, 8, 10), (3, 5, 8), (4, 8, 12)):
        L = N*np.sqrt(J0)
        count = N*N*J0
        probs = rng.uniform(.2, 1., size=m)
        probs /= probs.sum()
        ps = []
        for _ in range(J0):
            groups = rng.permutation(m)//2
            amp = np.sqrt(probs/np.bincount(groups, weights=probs)[groups])
            K = (groups[:, None] == groups[None, :])*np.outer(amp, amp)
            close(K@K, K)
            close(K@np.sqrt(probs), np.sqrt(probs))
            ps.append(K)
        P = np.mean(ps, axis=0)
        c = np.column_stack((rng.normal(size=(m, 2)), np.sqrt(probs)))
        invq = np.linalg.solve(np.eye(m)+count*(np.eye(m)-P), c)
        d0 = count/(1+count)
        exact = c.T@invq
        out = c.copy()
        for _ in range(1, count):
            out = c+d0*(P@out)
        val = (1-d0)*c.T@out
        positive(exact-val)
        positive(val-(1-np.exp(-.5))*exact)
        fixed.append(val[-1, -1])
        # Direct-sum reflection simulation, no simultaneous diagonalization.
        a = 1-1/L
        degree = math.ceil(L)
        buf = np.tile(c, (J0, 1, 1))
        z = np.zeros_like(buf)
        for _ in range(degree):
            z = z*a+buf
            buf = 2*np.matmul(ps, buf)-buf
            buf = 2*buf.mean(axis=0)-buf
        z *= (1-a)/(1-a**degree)
        direct = sum(t.T@t for t in z)/J0
        lam, U = np.linalg.eigh(P)
        t = np.arccos(np.clip(2*lam-1, -1, 1))
        rho = (1+a**(2*degree)-2*a**degree*np.cos(degree*t))/(1-a**degree)**2
        rho /= 1+4*a*count*(1-lam)
        target = c.T@(U*rho)@U.T@c
        errs.append(np.max(abs(target-direct)))
        positive(direct-exact/4)
        positive(((1+np.exp(-1))/(1-np.exp(-1)))**2*exact-direct)
    assert max(errs) < 1.e-9
    print('NH51-53 resolvents, truncated sums and reflected integrals', len(errs),
          'max error', max(errs), 'minimum retained constant', min(fixed))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError("Assertions must be enabled.")
    files()
    su2()
    batching()
    filters()
    orbit()
    metrics()
    controls()
    intervals()
    pair_bills()
    discrete_projection()
    if args.lean:
        audit()
    print("NH208 finite checks passed. No production sampling.")

